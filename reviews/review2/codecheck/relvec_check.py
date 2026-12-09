#!/usr/bin/env python3
"""review2: is H (1614 facet vectors of L10_21609.facets.json) exactly the set of Voronoi-relevant vectors of L10?
(Not needed for the upper bound: P = {2x.h <= h.h, h in H} contains Vor(L10) for ANY set of lattice vectors H.)
Voronoi's criterion: v != 0 is relevant iff +-v are the only minimal-norm vectors of the coset v + 2L.
Own exact Fincke-Pohst enumeration of all lattice vectors with norm <= B, B raised until every nonzero class of L/2L is hit
and every class minimum is < B (so the minimal vectors of each class are all enumerated)."""
import json, math, time
from fractions import Fraction as F
T0 = time.time()
C = json.load(open('prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json'))
G = [[F(x) for x in r] for r in C['gram']]; n = len(G); H = {tuple(h) for h in C['facet_vectors']}
dd = [F(0)]*n; mu = [[F(0)]*n for _ in range(n)]; A = [r[:] for r in G]
for i in range(n):
    dd[i] = A[i][i]
    for j in range(i+1, n): mu[i][j] = A[i][j]/dd[i]
    for j in range(i+1, n):
        for k in range(i+1, n): A[j][k] -= mu[i][j]*dd[i]*mu[i][k]
def norm(x): return sum(x[i]*G[i][j]*x[j] for i in range(n) for j in range(n))
def enum(B):
    out = []; x = [0]*n
    def rec(i, rem):
        if i < 0: out.append(tuple(x)); return
        c = -sum(mu[i][j]*x[j] for j in range(i+1, n)); r2 = rem/dd[i]
        r = math.isqrt(int(r2) + 1) + 1
        for y in range(math.floor(c) - r - 1, math.ceil(c) + r + 2):
            if (y - c)**2 <= r2: x[i] = y; rec(i-1, rem - dd[i]*(y-c)**2)
        x[i] = 0
    rec(n-1, B); return [v for v in out if any(v)]
B = F(7)
while True:
    vs = enum(B); cls = {}
    for v in vs:
        k = tuple(a % 2 for a in v); nv = norm(v)
        if k not in cls or nv < cls[k][0]: cls[k] = [nv, [v]]
        elif nv == cls[k][0]: cls[k][1].append(v)
    if len(cls) == 2**n - 1 and all(m < B for m, _ in cls.values()): break
    B = B*5/4
rel = {v for m, l in cls.values() if len(l) == 2 for v in l}
print(f'B={B} ({float(B):.4f}): {len(vs)} vectors, {len(cls)}/{2**n-1} classes hit, max class minimum {float(max(m for m, _ in cls.values())):.4f}')
print(f'relevant vectors: {len(rel)}; H size {len(H)}; H == relevant: {rel == H}; H - rel: {len(H - rel)}; rel - H: {len(rel - H)}')
print(f'min norm in H: {min(norm(h) for h in H)}; max norm in H: {float(max(norm(h) for h in H)):.6f}; {time.time()-T0:.1f}s')
