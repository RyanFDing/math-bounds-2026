#!/usr/bin/env python3
"""Completeness check of a vertex list of P={c: 2 c^T G h <= h^T G h, h in facets} by edge-closure.
usage: complete_check.py covrad.json vertices(.xz|plain) [--worker k --nworkers m] [--out result.json] [--max-vertices N]
Pass 1 streams the file, hashes every exactly-reduced vertex (t,c)/gcd to 128 bits (two independent universal
64-bit hashes), keeps sorted arrays (16 bytes/vertex).  Pass 2 re-streams, takes lines with index%m==k, and for each
such vertex x: tight facets (exact int), extreme rays d of the tangent cone {d: Ah.d<=0 on tight} (exact, PPL),
other endpoint x+s*d with s=min over facets with Ah.d>0 (exact Fractions among all float-near-minimal candidates),
reduced, hashed, looked up.  Missing endpoints are reported.  (Only the listed points' membership/rank are assumed
checked by verify_direct.py; this script also re-checks that each point is feasible.)"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[v] = '1'
import sys, json, ast, lzma, time, argparse
from fractions import Fraction as F
from math import gcd
from functools import reduce
import numpy as np
import ppl

M64 = (1 << 64) - 1
def mk_mults(n, seed):
    r = np.random.default_rng(seed)
    return [int(x) | 1 for x in r.integers(1, 2**63, size=n+1, dtype=np.int64)] 
def fin_py(x):   # splitmix64 finaliser
    x &= M64; x ^= x >> 30; x = (x*0xBF58476D1CE4E5B9) & M64; x ^= x >> 27; x = (x*0x94D049BB133111EB) & M64; x ^= x >> 31; return x
def fin_np(x):
    x = x ^ (x >> np.uint64(30)); x = x*np.uint64(0xBF58476D1CE4E5B9); x = x ^ (x >> np.uint64(27)); x = x*np.uint64(0x94D049BB133111EB); return x ^ (x >> np.uint64(31))
def hash_np(V, MU):   # V int64 (m, n+1) already reduced; returns (hi, lo) uint64
    U = V.view(np.uint64) if V.flags['C_CONTIGUOUS'] else np.ascontiguousarray(V).view(np.uint64)
    out = []
    with np.errstate(over='ignore'):
        for mu in MU:
            acc = np.zeros(V.shape[0], dtype=np.uint64)
            for j in range(V.shape[1]): acc += U[:, j]*np.uint64(mu[j])
            out.append(fin_np(acc))
    return out
def hash_py(vec, MU):
    return [fin_py(sum((int(vec[j]) & M64)*mu[j] for j in range(len(vec)))) for mu in MU]

def read_blocks(path):
    f = lzma.open(path, 'rb') if path.endswith('.xz') else open(path, 'rb')
    while True:
        b = f.readlines(32_000_000)
        if not b: return
        yield b
def parse(block, n):
    raw = b''.join(l for l in block if l.strip() and not l.lstrip().startswith(b'#'))
    if not raw: return np.zeros((0, n+1), dtype=np.int64)
    arr = np.fromstring(raw, dtype=np.float64, sep=' ')
    if arr.size % (n+1) or np.abs(arr).max() >= 2**52: raise SystemExit('vertex file: bad row length or entries >= 2^52')
    return arr.reshape(-1, n+1).astype(np.int64)
def reduce_rows(V):
    g = np.gcd.reduce(V, axis=1); g[g == 0] = 1
    return V//g[:, None]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('covrad'); ap.add_argument('vertices')
    ap.add_argument('--worker', type=int, default=0); ap.add_argument('--nworkers', type=int, default=1)
    ap.add_argument('--out', default=None); ap.add_argument('--max-vertices', type=int, default=None)
    a = ap.parse_args(); T0 = time.time()
    cov = json.load(open(a.covrad)); g = cov['gram']; g = ast.literal_eval(g) if isinstance(g, str) else g
    G = [[F(x) for x in r] for r in g]; n = len(G)
    Hs = np.array(cov['facet_vectors'], dtype=np.int64); nf = Hs.shape[0]; assert Hs.shape == (nf, n)
    den = 1
    for r in G:
        for x in r: den = den*x.denominator//gcd(den, x.denominator)
    Gi = np.array([[int(x*den) for x in r] for r in G], dtype=np.int64)
    Ah = Hs @ Gi; hh = np.einsum('ij,ij->i', Ah, Hs)
    Ah_py = Ah.tolist(); hh_py = [int(x) for x in hh]
    MU = [mk_mults(n, 777), mk_mults(n, 31337)]
    # ---- pass 1
    his = []; los = []; nread = 0
    for b in read_blocks(a.vertices):
        V = reduce_rows(parse(b, n)); nread += V.shape[0]
        hi, lo = hash_np(V, MU); his.append(hi); los.append(lo)
    if nread == 0:
        res = {'error': 'empty vertex list', 'complete': False}; json.dump(res, open(a.out or 'complete_check_empty.json', 'w')); print(res); return 1
    hi = np.concatenate(his); lo = np.concatenate(los); del his, los
    o = np.argsort(hi, kind='stable'); hi = hi[o]; lo = lo[o]; del o
    ndup = int(((hi[1:] == hi[:-1]) & (lo[1:] == lo[:-1])).sum())
    print(f'pass1: {nread} vertices hashed, {ndup} duplicate (reduced) entries, {time.time()-T0:.1f}s', flush=True)
    def member(h0, l0):   # arrays uint64
        i = np.searchsorted(hi, h0, side='left'); res = np.zeros(h0.shape, dtype=bool)
        for k in range(h0.shape[0]):
            j = int(i[k])
            while j < hi.shape[0] and hi[j] == h0[k]:
                if lo[j] == l0[k]: res[k] = True; break
                j += 1
        return res
    # ---- pass 2
    ncheck = 0; nedges = 0; missing = []; nmiss = 0; infeasible = 0; unbounded = 0; nonvertex = 0; idx = 0
    t2 = time.time(); pend = []   # (hash_hi, hash_lo, info)
    def flush():
        nonlocal nmiss
        if not pend: return
        h0 = np.array([p[0] for p in pend], dtype=np.uint64); l0 = np.array([p[1] for p in pend], dtype=np.uint64)
        m = member(h0, l0)
        for k in np.where(~m)[0]:
            nmiss += 1
            if len(missing) < 20: missing.append(pend[k][2])
        pend.clear()
    done = False
    for b in read_blocks(a.vertices):
        V = reduce_rows(parse(b, n))
        for row in V:
            if idx % a.nworkers != a.worker: idx += 1; continue
            idx += 1
            T = int(row[0]); c = [int(x) for x in row[1:]]
            slack = [T*hh_py[i] - 2*sum(Ah_py[i][j]*c[j] for j in range(n)) for i in range(nf)] if False else None
            cv = np.array(c, dtype=object)
            sl = T*hh.astype(object) - 2*(Ah.astype(object).dot(cv))
            if (sl < 0).any(): infeasible += 1; continue
            tight = [i for i in range(nf) if sl[i] == 0]
            cs = ppl.Constraint_System()
            vs = [ppl.Variable(j) for j in range(n)]
            for i in tight: cs.insert(sum(-Ah_py[i][j]*vs[j] for j in range(n)) >= 0)
            P = ppl.C_Polyhedron(cs)
            rays = []; lines = 0
            for gen in P.minimized_generators():
                if gen.is_ray(): rays.append([int(x) for x in gen.coefficients()])
                elif gen.is_line(): lines += 1
            if lines or len(rays) < n: nonvertex += 1; continue
            ncheck += 1
            for d in rays:
                ad = [sum(Ah_py[i][j]*d[j] for j in range(n)) for i in range(nf)]
                pos = [i for i in range(nf) if ad[i] > 0]
                if not pos: unbounded += 1; continue
                nedges += 1
                # s_i = sl_i/(2 T ad_i) ; sl_i = T*hh - 2Ah.c  (x=c/T, constraint 2Ah.x<=hh)
                fl = [float(sl[i])/(2.0*T*ad[i]) for i in pos]; fmn = min(fl)
                cand = [i for i, f in zip(pos, fl) if f <= fmn*(1+1e-9)]
                s = min(F(int(sl[i]), 2*T*ad[i]) for i in cand)
                # y = c/T + s d = (c*q + T*p*d)/(T*q)
                p_, q_ = s.numerator, s.denominator
                yt = T*q_; yc = [c[j]*q_ + T*p_*d[j] for j in range(n)]
                gg = reduce(gcd, yc + [yt]); yt //= gg; yc = [x//gg for x in yc]
                hh2 = hash_py([yt] + yc, MU)
                pend.append((np.uint64(hh2[0]), np.uint64(hh2[1]), {'vertex': [T]+c, 'dir': d, 'endpoint': [yt]+yc}))
            if len(pend) > 400: flush()
            if a.max_vertices and ncheck >= a.max_vertices: done = True; break
        if done: break
    flush()
    dt = time.time()-t2
    res = {'covrad': a.covrad, 'vertices_file': a.vertices, 'worker': a.worker, 'nworkers': a.nworkers, 'n': n, 'nfacets': nf,
           'list_size': nread, 'duplicates_in_list': ndup, 'vertices_checked': ncheck, 'directed_edges_checked': nedges,
           'endpoints_missing': nmiss, 'missing_examples': missing, 'infeasible_listed_points': infeasible,
           'non_vertex_or_nonpointed': nonvertex, 'unbounded_rays': unbounded,
           'hash': '2 x universal 64-bit multiply-sum + splitmix64 finaliser (128 bits)',
           'sec_pass1': round(t2-T0, 1), 'sec_pass2': round(dt, 1), 'sec_per_vertex': round(dt/max(ncheck, 1), 5),
           'ok': nmiss == 0 and infeasible == 0 and nonvertex == 0 and unbounded == 0 and ncheck > 0}
    out = a.out or f'complete_check_worker{a.worker}of{a.nworkers}.json'
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'missing_examples'}), flush=True)
    return 0 if res['ok'] else 1
if __name__ == '__main__': sys.exit(main())
