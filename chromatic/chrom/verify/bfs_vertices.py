#!/usr/bin/env python3
"""Exact vertex enumeration of P = {c : 2 c^T G h <= h^T G h, h in H} by breadth-first search on its vertex graph
(low memory: visited set = sorted array of 128-bit BLAKE2b hashes of the reduced exact vertex).
Start vertex: exact LP optimum (PPL MIP_Problem). Edges at x: extreme rays of the tight cone (PPL, exact);
step: exact min ratio. The final list is closed under adjacency, hence complete (vertex graphs are connected).
Level-synchronous, W worker processes. Output: OUT/vertices.txt ('t c1..cn' = c/t), OUT/summary.json with exact max c^T G c / t^2.
Usage: bfs_vertices.py facets.json OUT W"""
import sys, os, json, time, hashlib, numpy as np
from fractions import Fraction as F
from math import gcd, lcm
from multiprocessing import Pool
import ppl
FAC, OUT, W = sys.argv[1], sys.argv[2], int(sys.argv[3])
cert = json.load(open(FAC)); n = cert["n"]
G = [[F(x) for x in r] for r in cert["gram"]]; H = cert["facet_vectors"]
den = 1
for r in G:
    for x in r: den = lcm(den, x.denominator)
Gi = [[int(x*den) for x in r] for r in G]
GH = np.array([[sum(Gi[i][j]*h[j] for j in range(n)) for i in range(n)] for h in H], dtype=np.int64)
HH = np.array([sum(h[i]*int(GH[k][i]) for i in range(n)) for k, h in enumerate(H)], dtype=np.int64)
GHo = [[int(v) for v in r] for r in GH]; HHo = [int(v) for v in HH]
MAXGH = int(np.abs(GH).max()); MAXHH = int(np.abs(HH).max())
Gf = np.array([[float(x) for x in r] for r in G])
def red(D, c):
    g = D
    for v in c: g = gcd(g, v)
    return (D//g,) + tuple(v//g for v in c)
def hk(t):
    d = hashlib.blake2b(repr(t).encode(), digest_size=16).digest()
    return int.from_bytes(d[:8], "big", signed=True), int.from_bytes(d[8:], "big", signed=True)
X = [ppl.Variable(i) for i in range(n)]
def Bvec(D, c):
    if max(abs(v) for v in c)*MAXGH*n*2 < 2**62 and D*MAXHH < 2**62:
        return D*HH - 2*(GH @ np.array(c, dtype=np.int64))
    return np.array([D*HHo[i] - 2*sum(GHo[i][j]*c[j] for j in range(n)) for i in range(len(H))], dtype=object)
def neighbours(t):
    D, c = t[0], list(t[1:])
    B = Bvec(D, c)
    assert (B >= 0).all(), "not in P"
    T = np.nonzero(B == 0)[0]
    cs = ppl.Constraint_System()
    for i in T: cs.insert(sum(GHo[i][j]*X[j] for j in range(n)) <= 0)
    gens = ppl.C_Polyhedron(cs).minimized_generators()
    assert all(not g.is_line() for g in gens), "not a vertex"
    rays = [[int(v) for v in g.coefficients()] for g in gens if g.is_ray()]
    Bf = B.astype(float); out = []
    for d in rays:
        if max(abs(v) for v in d)*MAXGH*n < 2**62: a = GH @ np.array(d, dtype=np.int64); ao = None
        else: ao = [sum(GHo[i][j]*d[j] for j in range(n)) for i in range(len(H))]; a = np.array(ao, dtype=float)
        pos = np.nonzero(a > 0)[0]
        r = Bf[pos]/a[pos].astype(float); m = r.min()
        best = None
        for i in pos[r <= m*(1+1e-7) + 1e-300]:
            i = int(i); ai = int(a[i]) if ao is None else ao[i]; bi = int(B[i])
            if best is None or bi*best[1] < best[0]*ai: best = (bi, ai)
        Bs, As = best
        out.append(red(2*D*As, [2*As*c[j] + Bs*d[j] for j in range(n)]))
    return out, len(T), len(rays)
VIS = None
def isvis(h):
    i = np.searchsorted(VIS["a"], h[0])
    while i < len(VIS) and VIS["a"][i] == h[0]:
        if VIS["b"][i] == h[1]: return True
        i += 1
    return False
def work(args):
    lvl, part = args
    global VIS
    VIS = np.load(f"{OUT}/visited.npy")
    seen = set(); nv = 0; rays = 0; maxtight = 0
    fo = open(f"{OUT}/cand_{lvl}_{part}.txt", "w")
    for line in open(f"{OUT}/front_{lvl}_{part}.txt"):
        t = tuple(int(v) for v in line.split())
        nb, nt, nr = neighbours(t); nv += 1; rays += nr; maxtight = max(maxtight, nt)
        for y in nb:
            h = hk(y)
            if h in seen or isvis(h): continue
            seen.add(h); fo.write(f"{h[0]} {h[1]} " + " ".join(map(str, y)) + "\n")
    fo.close()
    return nv, rays, maxtight
def main():
    os.makedirs(OUT, exist_ok=True)
    st = f"{OUT}/state.json"
    def norms(ts):
        A = np.array([[float(v) for v in t] for t in ts]); C = A[:, 1:]/A[:, :1]
        return np.einsum('ij,jk,ik->i', C, Gf, C)
    if os.path.exists(st):
        S = json.load(open(st)); lvl, total, fmax = S["lvl"], S["total"], S["fmax"]; cand_max = [tuple(t) for t in S["cand_max"]]
        nfront = S["nfront"]; t0 = time.time() - S["seconds"]
        print("resuming at level", lvl, "total", total, flush=True)
    else:
        cs = ppl.Constraint_System()
        for i in range(len(H)): cs.insert(sum(-2*GHo[i][j]*X[j] for j in range(n)) + HHo[i] >= 0)
        rng = np.random.default_rng(1); obj = sum(int(v)*X[j] for j, v in enumerate(rng.integers(-1000, 1000, size=n)))
        mip = ppl.MIP_Problem(n, cs, obj, "maximization"); p = mip.optimizing_point()
        t0v = red(int(p.divisor()), [int(v) for v in p.coefficients()])
        np.save(f"{OUT}/visited.npy", np.array([hk(t0v)], dtype=[("a", np.int64), ("b", np.int64)]))
        with open(f"{OUT}/vertices.txt", "w") as vf:
            vf.write("# vertices: t c1..cn meaning c/t (BFS on the vertex graph)\n"); vf.write(" ".join(map(str, t0v)) + "\n")
        for k in range(W):
            with open(f"{OUT}/front_0_{k}.txt", "w") as f:
                if k == 0: f.write(" ".join(map(str, t0v)) + "\n")
        lvl, total, nfront, t0 = 0, 1, 1, time.time(); fmax = float(norms([t0v])[0]); cand_max = [t0v]
        json.dump(dict(lvl=lvl, total=total, fmax=fmax, cand_max=[list(t) for t in cand_max], nfront=nfront, seconds=0), open(st, "w"))
    with Pool(W) as pool:
        while nfront:
            res = pool.map(work, [(lvl, k) for k in range(W)])
            newh = set(); nnew = 0
            outs = [open(f"{OUT}/front_{lvl+1}_{k}.txt", "w") for k in range(W)]
            vf = open(f"{OUT}/vertices.txt", "a"); buf = []
            def flushbuf():
                nonlocal fmax, cand_max
                v = norms(buf); m = v.max()
                if m > fmax*(1+1e-9): cand_max = [buf[i] for i in np.nonzero(v >= m*(1-1e-9))[0]]; fmax = float(m)
                elif m >= fmax*(1-1e-9): cand_max += [buf[i] for i in np.nonzero(v >= fmax*(1-1e-9))[0]]
            for k in range(W):
                for line in open(f"{OUT}/cand_{lvl}_{k}.txt"):
                    a = line.split(); h = (int(a[0]), int(a[1]))
                    if h in newh: continue
                    newh.add(h); s_ = " ".join(a[2:]) + "\n"
                    outs[nnew % W].write(s_); vf.write(s_); nnew += 1
                    buf.append(tuple(int(v) for v in a[2:]))
                    if len(buf) == 200000: flushbuf(); buf = []
            if buf: flushbuf(); buf = []
            for f in outs: f.close()
            vf.close()
            if newh:
                V = np.load(f"{OUT}/visited.npy")
                NH = np.array(list(newh), dtype=[("a", np.int64), ("b", np.int64)]); del newh
                V = np.concatenate([V, NH]); del NH; V.sort(order=["a", "b"]); np.save(f"{OUT}/visited.tmp.npy", V); del V
                os.replace(f"{OUT}/visited.tmp.npy", f"{OUT}/visited.npy")
            total += nnew; lvl += 1; nfront = nnew
            json.dump(dict(lvl=lvl, total=total, fmax=fmax, cand_max=[list(t) for t in cand_max], nfront=nfront, seconds=round(time.time()-t0, 1)), open(st, "w"))
            for k in range(W):
                for fn in (f"{OUT}/cand_{lvl-1}_{k}.txt", f"{OUT}/front_{lvl-1}_{k}.txt"):
                    if os.path.exists(fn): os.remove(fn)
            print(f"level {lvl}: expanded {sum(r[0] for r in res)}, new {nnew}, total {total}, rays {sum(r[1] for r in res)}, max tight {max(r[2] for r in res)}, {time.time()-t0:.0f}s", flush=True)
    best = None; cnt = 0
    for t in cand_max:
        v = sum(t[1+i]*G[i][j]*t[1+j] for i in range(n) for j in range(n))/(t[0]*t[0])
        if best is None or v > best: best, cnt = v, 1
        elif v == best: cnt += 1
    json.dump(dict(n=n, n_vertices=total, R2_upper=f"{best.numerator}/{best.denominator}", R2_float=float(best), vertices_at_max_among_candidates=cnt,
                   levels=lvl, seconds=round(time.time()-t0, 1)), open(f"{OUT}/summary.json", "w"), indent=1)
    print("DONE", total, "vertices; R2 =", best, float(best), flush=True)
if __name__ == "__main__": main()
