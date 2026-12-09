#!/usr/bin/env python3
"""(hash-set version: membership by a 128-bit BLAKE2b hash of the reduced exact tuple; collision probability ~ N^2/2^128)
Completeness of a polytope vertex list by adjacency closure (independent of Normaliz's and PPL's global enumeration).
P = {c : 2 c^T G h <= h^T G h, h in H}. Given a list S of points of P each of which is a vertex (checked by verify2),
S is the full vertex set iff every edge from every s in S ends in S (the vertex graph of a polytope is connected).
For each vertex x: tight set T(x) (exact integers); edge directions = extreme rays of the cone {d : (G h).d <= 0, h in T(x)}
(computed exactly by PPL on this small cone); step t* = min over h with a_h = (Gh).d > 0 of b_h / a_h, b_h = h.h/2 - (Gh).x
(float screen keeping every h within relative 1e-7 of the float minimum, then exact integer comparison); neighbour x + t* d exactly;
require it to be in S. Usage: adjacency_closure.py cert.json vertices.txt.xz worker nworkers out.json"""
import sys, json, lzma, time, numpy as np
from fractions import Fraction as F
from math import gcd, lcm
import ppl
cert = json.load(open(sys.argv[1])); n = cert["n"]
g = cert["gram"]; g = json.loads(g.replace("'", '"')) if isinstance(g, str) else g
G = [[F(x) for x in r] for r in g]
H = cert["facet_vectors"]; H = json.loads(H) if isinstance(H, str) else H
den = 1
for r in G:
    for x in r: den = lcm(den, x.denominator)
Gi = [[int(x*den) for x in r] for r in G]
GH = np.array([[sum(Gi[i][j]*h[j] for j in range(n)) for i in range(n)] for h in H], dtype=np.int64)   # rows: den*G h
HH = np.array([sum(h[i]*int(GH[k][i]) for i in range(n)) for k, h in enumerate(H)], dtype=np.int64)    # den*h.h
GHo = [[int(v) for v in row] for row in GH]; HHo = [int(v) for v in HH]
def norm_tuple(D, c):
    gg = D
    for v in c: gg = gcd(gg, v)
    return (D//gg,) + tuple(v//gg for v in c)
import hashlib
def hkey(t): return int.from_bytes(hashlib.blake2b(repr(t).encode(), digest_size=16).digest()[:8], "big", signed=True), int.from_bytes(hashlib.blake2b(repr(t).encode(), digest_size=16).digest()[8:], "big", signed=True)
w, nw = int(sys.argv[3]), int(sys.argv[4])
chunks = []; cur = []; idx = 0
op = lzma.open if sys.argv[2].endswith(".xz") else open
for line in op(sys.argv[2], "rt"):
    a = line.split()
    if not a or a[0].startswith("#"): continue
    cur.append(hkey(norm_tuple(int(a[0]), [int(v) for v in a[1:]]))); idx += 1
    if len(cur) == 500000: chunks.append(np.array(cur, dtype=[("a", np.int64), ("b", np.int64)])); cur = []
if cur: chunks.append(np.array(cur, dtype=[("a", np.int64), ("b", np.int64)]))
HS = np.concatenate(chunks); del chunks, cur
HS.sort(order=["a", "b"])
def member(t):
    a, b = hkey(t); i = np.searchsorted(HS["a"], a)
    while i < len(HS) and HS["a"][i] == a:
        if HS["b"][i] == b: return True
        i += 1
    return False
class _S:
    def __len__(self): return len(HS)
    def __contains__(self, t): return member(t)
S = _S()
LIMIT = int(sys.argv[6]) if len(sys.argv) > 6 else None
def mine_iter():
    k = 0; got = 0
    for line in op(sys.argv[2], "rt"):
        a = line.split()
        if not a or a[0].startswith("#"): continue
        if k % nw == w:
            yield norm_tuple(int(a[0]), [int(v) for v in a[1:]]); got += 1
            if LIMIT and got >= LIMIT: return
        k += 1
mine = mine_iter()
print(f"worker {w}: |S| = {len(S)}", flush=True)
assert max(abs(int(v)) for v in GH.ravel()) < 2**40 and max(abs(int(v)) for v in HH) < 2**40
t0 = time.time(); nrays = 0; bad = []; maxt = 0
X = [ppl.Variable(i) for i in range(n)]
for k, (D, *c) in enumerate(mine):
    # B_h = D*den*h.h - 2*(den G h).c  = 2*den*D*b_h  (exact Python ints)
    B = [D*HHo[i] - 2*sum(GHo[i][j]*c[j] for j in range(n)) for i in range(len(H))]
    assert min(B) >= 0, "point not in P"
    T = [i for i in range(len(H)) if B[i] == 0]
    cs = ppl.Constraint_System()
    for i in T: cs.insert(sum(GHo[i][j]*X[j] for j in range(n)) <= 0)
    cone = ppl.C_Polyhedron(cs)
    gens = cone.minimized_generators()
    rays = [[int(v) for v in gg.coefficients()] for gg in gens if gg.is_ray()]
    assert all(not gg.is_line() for gg in gens), "cone has a line (x not a vertex)"
    Bf = np.array(B, dtype=float)
    for d in rays:
        nrays += 1
        a = GH @ np.array(d, dtype=np.int64)            # den*(G h).d, exact int64 (bounded)
        pos = np.nonzero(a > 0)[0]
        r = Bf[pos]/a[pos]; m = r.min()
        cand = pos[r <= m*(1+1e-7) + 1e-300]
        best = None
        for i in cand:                                   # exact min of B_i / a_i
            i = int(i); ai = int(a[i])
            if best is None or B[i]*best[1] < best[0]*ai: best = (B[i], ai)
        Bs, As = best
        # a = den*(Gh).d, B = 2 den D b  ->  t = b/(Gh.d) = B/(2 D a);  y = c/D + t d = (2 a c + B d)/(2 D a)
        Dn = 2*D*As
        y = norm_tuple(Dn, [2*As*c[j] + Bs*d[j] for j in range(n)])
        if y not in S: bad.append((list((D, *c)), d, list(y)))
    if k % 20000 == 0: print(f"worker {w}: {k} vertices, {nrays} rays, missing {len(bad)}, {time.time()-t0:.0f}s", flush=True)
res = dict(worker=w, nworkers=nw, vertices_checked=k+1, rays=nrays, neighbours_missing=len(bad), examples=bad[:5], seconds=round(time.time()-t0, 1))
json.dump(res, open(sys.argv[5], "w"), indent=1); print(res, flush=True)
