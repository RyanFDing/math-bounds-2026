#!/usr/bin/env python3
"""review2 Part A, targeted test of the common-mode component of bfs_vertices.py / complete_check2.py:
the edge directions at a (degenerate) vertex = extreme rays of the tangent cone {d : A_T d <= 0}, which both scripts
take from PPL's minimized_generators.  Here they are recomputed by an own exact double-description implementation
(simplicial start + one constraint at a time + ALGEBRAIC adjacency test rank(A_{Z(p) cap Z(q)}) = n-2, flint exact ranks),
compared with PPL as sets of primitive integer vectors, and each edge endpoint is recomputed by an exact min-ratio over ALL
facets (Fractions, no float screen).  Optionally every endpoint is looked up (exactly, no hashing) in a full vertex file.
usage: ray_check.py facets.json vertices.txt NREAD NSAMPLE seed [full_vertex_file_for_membership] [out.json]"""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ[v] = '1'
import sys, json, time, random
from fractions import Fraction as F
from math import gcd, lcm
from functools import reduce
import numpy as np
import flint, ppl

fac, vfile, NREAD, NS, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
full = sys.argv[6] if len(sys.argv) > 6 and sys.argv[6] != '-' else None
outp = sys.argv[7] if len(sys.argv) > 7 else None
cov = json.load(open(fac)); n = cov['n']
G = [[F(x) for x in r] for r in cov['gram']]; H = cov['facet_vectors']; nf = len(H)
den = reduce(lcm, [x.denominator for r in G for x in r], 1)
Gi = [[int(x*den) for x in r] for r in G]
A = [[sum(Gi[j][k]*h[k] for k in range(n)) for j in range(n)] for h in H]       # A_i = G h_i (scaled): constraint 2 A_i.x <= b_i
b = [sum(A[i][j]*H[i][j] for j in range(n)) for i in range(nf)]                # b_i = h_i^T G h_i (scaled)
An = np.array(A, dtype=object); bt = np.array(b, dtype=object)

def prim(v):
    g = reduce(gcd, v, 0); return tuple(x//g for x in v)
def rank(rows):
    if not rows: return 0
    return flint.fmpz_mat(len(rows), n, [x for r in rows for x in r]).rank()
def dot(a, d): return sum(x*y for x, y in zip(a, d))

def my_rays(T):
    """extreme rays of {d : A_i.d <= 0, i in T} (assumed pointed) by own double description"""
    rows = [A[i] for i in T]
    # choose n independent rows greedily
    basis = []; rest = []
    for r in rows:
        if len(basis) < n and rank(basis + [r]) == len(basis) + 1: basis.append(r)
        else: rest.append(r)
    assert len(basis) == n, 'not pointed'
    M = flint.fmpq_mat(n, n, [x for r in basis for x in r]); Minv = M.inv()
    rays = []
    for j in range(n):    # r_j = -Minv e_j : basis_i . r_j = -delta_ij
        col = [-Minv[i, j] for i in range(n)]
        L = reduce(lcm, [int(c.q) for c in col], 1); rays.append(prim([int(c*L) for c in col]))
    done = list(basis)
    for a in rest:
        vals = [dot(a, r) for r in rays]
        pos = [r for r, v in zip(rays, vals) if v > 0]; neg = [(r, v) for r, v in zip(rays, vals) if v < 0]
        zer = [r for r, v in zip(rays, vals) if v == 0]
        new = [r for r, _ in neg] + zer
        Z = {r: frozenset(k for k, c in enumerate(done) if dot(c, r) == 0) for r in rays}
        for p in pos:
            ap = dot(a, p)
            for q, aq in neg:
                common = Z[p] & Z[q]
                if len(common) < n-2 or rank([done[k] for k in common]) != n-2: continue
                new.append(prim([ap*qq - aq*pp for pp, qq in zip(p, q)]))
        rays = list(dict.fromkeys(new)); done.append(a)
    return set(rays)

def ppl_rays(T):
    X = [ppl.Variable(j) for j in range(n)]; cs = ppl.Constraint_System()
    for i in T: cs.insert(sum(A[i][j]*X[j] for j in range(n)) <= 0)
    gens = ppl.C_Polyhedron(cs).minimized_generators()
    assert not any(g.is_line() for g in gens)
    return set(prim([int(v) for v in g.coefficients()]) for g in gens if g.is_ray())

def check_extreme(T, r):
    vals = [dot(A[i], r) for i in T]
    return all(v <= 0 for v in vals) and rank([A[i] for i, v in zip(T, vals) if v == 0]) == n-1

def endpoint(D, c, d):
    # x = c/D ; slack_i = D b_i - 2 A_i.c ; along x + s d: slack_i/D - 2 s A_i.d >= 0 ; s* = min slack_i/(2 D A_i.d) over A_i.d > 0
    # exact: compare fractions by integer cross-multiplication over ALL facets with A_i.d > 0 (no float screen)
    ad = An.dot(np.array(d, dtype=object)); sl = D*bt - 2*An.dot(np.array(c, dtype=object))
    best = None
    for i in np.nonzero(ad > 0)[0]:
        num, dn = int(sl[i]), 2*D*int(ad[i])
        if best is None or num*best[1] < best[0]*dn: best = (num, dn)
    assert best is not None and best[0] > 0
    s = F(best[0], best[1])
    y = [F(ci, D) + s*di for ci, di in zip(c, d)]
    L = reduce(lcm, [q.denominator for q in y], 1); vec = [L] + [int(q*L) for q in y]
    return prim(vec)

T0 = time.time()
# stream the vertex file (first NREAD vertices; NREAD=0 means all) in chunks, exact int64 slacks (bound asserted),
# keep reservoir samples per class: tight>=18 / 15..17 / 11..14 / 10
rng = random.Random(seed)
An64 = np.array(A, dtype=np.int64); b64 = np.array(b, dtype=np.int64)
ntop = NS//5; nhi = NS//3; nsimp = max(NS//10, 1); ndeg = NS - ntop - nhi - nsimp
res_ = {'top': [], 'hi': [], 'deg': [], 'simp': []}; seen_ = {k: 0 for k in res_}; cap = {'top': ntop, 'hi': nhi, 'deg': ndeg, 'simp': nsimp}
hist = {}; nread = 0
def flushchunk(buf):
    global nread
    V64 = np.array(buf, dtype=np.int64); assert V64.shape[1] == n+1 and (V64[:, 0] > 0).all()
    assert int(np.abs(V64).max())*int(np.abs(An64).max())*n*2 + int(V64[:, 0].max())*int(b64.max()) < 2**62
    SL = V64[:, :1]*b64[None, :] - 2*(V64[:, 1:] @ An64.T)
    assert (SL >= 0).all(), 'listed point not in P'
    nt = (SL == 0).sum(axis=1)
    for k in np.unique(nt): hist[int(k)] = hist.get(int(k), 0) + int((nt == k).sum())
    for v, k in zip(buf, nt):
        cl = 'top' if k >= 18 else ('hi' if k >= 15 else ('deg' if k > n else 'simp'))
        seen_[cl] += 1
        if len(res_[cl]) < cap[cl]: res_[cl].append(v)
        else:
            j = rng.randrange(seen_[cl])
            if j < cap[cl]: res_[cl][j] = v
    nread += len(buf)
buf = []
with open(vfile) as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        buf.append(tuple(int(x) for x in line.split()))
        if len(buf) == 20000: flushchunk(buf); buf = []
        if NREAD and nread + len(buf) >= NREAD: break
if buf: flushchunk(buf)
print('read', nread, 'vertices; tight-count histogram', dict(sorted(hist.items())), f'{time.time()-T0:.0f}s', flush=True)
def tight(v):
    D, c = v[0], np.array(v[1:], dtype=object)
    sl = D*bt - 2*An.dot(c)
    assert (sl >= 0).all(), 'listed point not in P'
    return [int(i) for i in np.nonzero(sl == 0)[0]]
verts = res_['top'] + res_['hi'] + res_['deg'] + res_['simp']; sample = list(range(len(verts)))
print('sample', len(sample), {k: len(v) for k, v in res_.items()}, flush=True)
mism = []; nrays = 0; neps = set(); ext_bad = 0; byk = {}
for m, i in enumerate(sample):
    v = verts[i]; T = tight(v)
    R1 = ppl_rays(T); R2 = my_rays(T)
    if R1 != R2: mism.append({'vertex': list(v), 'ppl_only': [list(r) for r in R1 - R2][:5], 'own_only': [list(r) for r in R2 - R1][:5]})
    for r in R1 | R2:
        if not check_extreme(T, r): ext_bad += 1
    nrays += len(R2); byk.setdefault(len(T), [0, 0]); byk[len(T)][0] += 1; byk[len(T)][1] += len(R2)
    for r in R2: neps.add(endpoint(v[0], list(v[1:]), list(r)))
    if (m+1) % 2000 == 0: print(f'  {m+1} vertices, {nrays} rays, mismatches {len(mism)}, {time.time()-T0:.0f}s', flush=True)
res = {'facets': fac, 'vertex_file': vfile, 'nread': nread, 'seed': seed, 'sample_classes': {k: len(v) for k, v in res_.items()}, 'tight_hist_read': hist, 'sampled': len(sample),
       'sampled_by_tightcount': {str(k): {'vertices': a, 'rays': r} for k, (a, r) in sorted(byk.items())},
       'rays_total': nrays, 'ppl_vs_own_mismatches': len(mism), 'mismatch_examples': mism[:5], 'non_extreme_rays': ext_bad,
       'distinct_endpoints': len(neps)}
if full:
    want = {e: False for e in neps}; nl = 0
    with open(full) as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            t = prim([int(x) for x in line.split()]); nl += 1
            if t in want: want[t] = True
    res['membership_file'] = full; res['membership_file_lines'] = nl
    res['endpoints_not_in_file'] = sum(1 for x in want.values() if not x)
    res['endpoints_not_in_file_examples'] = [list(e) for e, x in want.items() if not x][:5]
res['seconds'] = round(time.time()-T0, 1)
print(json.dumps({k: v for k, v in res.items() if k != 'mismatch_examples'}), flush=True)
if outp: json.dump(res, open(outp, 'w'), indent=1)
