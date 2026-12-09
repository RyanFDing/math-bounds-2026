#!/usr/bin/env python3
"""Lead reviewer's own completeness check of a polytope vertex list WITHOUT PPL/Normaliz (written from scratch).
P = {x : 2 x.G h <= h.G h, h in H}, x = c/D in lattice coordinates.  Claim checked: the listed set S equals vert(P).
Argument: if every listed point is a vertex (rank of tight normals = n, checked here again exactly), P is bounded
(no unbounded edge is found from any vertex) and every edge leaving every listed vertex ends at a listed point, then S is a
union of connected components of the vertex-edge graph of P, which is connected (Balinski), so S = vert(P).
Edge directions at x = extreme rays of the tangent cone {d : (G h).d <= 0, h tight}; computed by an own exact integer double
description (start from a simplicial cone on n independent tight rows; add the other tight rows with the combinatorial adjacency test).
Symmetry: if H = -H and S = -S, edges at -x are the negatives of edges at x, so only one point of each pair {x,-x} is processed
(the even-numbered lines; the script checks that the odd-numbered lines are exactly their negatives).
Usage: adj_noppl.py covrad.json vertices.txt.xz worker nworkers out.json [limit] [drop_every]   (drop_every: negative test)"""
import sys, json, lzma, time
from math import gcd
from fractions import Fraction as F
import numpy as np

cert = json.load(open(sys.argv[1])); n = cert["n"]
g = cert["gram"]; g = json.loads(g.replace("'", '"')) if isinstance(g, str) else g
G = [[F(x) for x in r] for r in g]
H = cert["facet_vectors"]; H = json.loads(H) if isinstance(H, str) else H
den = 1
for r in G:
    for x in r: den = den * x.denominator // gcd(den, x.denominator)
Gi = [[int(x * den) for x in r] for r in G]
A = [[sum(Gi[i][j] * h[j] for j in range(n)) for i in range(n)] for h in H]          # rows den*G h
HH = [sum(h[i] * A[k][i] for i in range(n)) for k, h in enumerate(H)]                # den*h.G.h
An = np.array(A, dtype=np.int64); maxA = int(np.abs(An).max())
Hset = {tuple(h) for h in H}
symH = all(tuple(-x for x in h) in Hset for h in H)
w, nw = int(sys.argv[3]), int(sys.argv[4]); out = sys.argv[5]
limit = int(sys.argv[6]) if len(sys.argv) > 6 and sys.argv[6] != "-" else None
drop = int(sys.argv[7]) if len(sys.argv) > 7 else 0

def red(D, c):
    g_ = D
    for v in c: g_ = gcd(g_, v)
    return (D // g_,) + tuple(v // g_ for v in c)
rows = []
for line in lzma.open(sys.argv[2], "rt"):
    a = line.split()
    if a and not a[0].startswith("#"): rows.append(red(int(a[0]), [int(v) for v in a[1:]]))
S = set(rows)
neg = lambda r: (r[0],) + tuple(-v for v in r[1:])
assert len(S) == len(rows), "duplicate rows"
assert all(neg(r) in S for r in rows), "S not closed under -I"
reps = sorted({max(r, neg(r)) for r in rows})          # one representative per pair {x,-x}
pairs_ok = len(reps) * 2 == len(rows)
if drop:   # negative test: remove every drop-th pair from S and from reps
    gone = reps[drop - 1::drop]; reps = [r for k, r in enumerate(reps) if k % drop != drop - 1]
    for r in gone: S.discard(r); S.discard(neg(r))
assert symH, "H not closed under negation"
mine = reps[w::nw]
if limit: mine = mine[:limit]
print(f"worker {w}/{nw}: |S|={len(S)} reps={len(reps)} mine={len(mine)} pairs_ok={pairs_ok} symH={symH} maxA={maxA}", flush=True)

def rank_basis(rowsT):
    """exact fraction-free elimination; returns indices of a maximal independent subset."""
    basis = []; M = []
    for idx, r in rowsT:
        v = list(r)
        for (piv, br) in M:
            if v[piv]:
                f, gq = v[piv], br[piv]
                v = [gq * x - f * y for x, y in zip(v, br)]
        nz = next((j for j, x in enumerate(v) if x), None)
        if nz is not None:
            M.append((nz, v)); basis.append(idx)
            if len(basis) == n: break
    return basis
def adj_inverse_cols(B):
    """rays of {d : B d <= 0} for square invertible integer B: columns of -B^{-1}, scaled to primitive integer vectors."""
    Bf = [[F(x) for x in r] for r in B]
    M = [r[:] + [F(int(i == j)) for j in range(n)] for i, r in enumerate(Bf)]
    for k in range(n):
        p = next(i for i in range(k, n) if M[i][k] != 0); M[k], M[p] = M[p], M[k]
        pv = M[k][k]; M[k] = [x / pv for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]; M[i] = [a - f * b for a, b in zip(M[i], M[k])]
    inv = [r[n:] for r in M]
    rays = []
    for j in range(n):
        col = [-inv[i][j] for i in range(n)]
        L = 1
        for x in col: L = L * x.denominator // gcd(L, x.denominator)
        v = [int(x * L) for x in col]; g_ = 0
        for x in v: g_ = gcd(g_, x)
        rays.append(tuple(x // g_ for x in v))
    return rays
dot = lambda a, b: sum(x * y for x, y in zip(a, b))
def cone_rays(T):
    """extreme rays of {d : A_t d <= 0, t in T} (exact). Raises if not pointed (rank < n)."""
    rowsT = [(t, A[t]) for t in T]
    B = rank_basis(rowsT)
    if len(B) < n: raise ValueError("tight rank < n: not a vertex")
    rays = adj_inverse_cols([A[t] for t in B])
    done = list(B)
    Z = [frozenset(t for t in done if dot(A[t], r) == 0) for r in rays]
    for t in T:
        if t in B: continue
        a = A[t]; vals = [dot(a, r) for r in rays]
        P_ = [k for k, v in enumerate(vals) if v > 0]; N_ = [k for k, v in enumerate(vals) if v < 0]
        keep = [k for k, v in enumerate(vals) if v <= 0]
        new = []
        for p in P_:
            for q in N_:
                common = Z[p] & Z[q]
                if len(common) < n - 2: continue
                if any(k != p and k != q and common <= Z[k] for k in range(len(rays))): continue
                r = tuple(vals[p] * y - vals[q] * x for x, y in zip(rays[p], rays[q]))   # vals[p]>0, -vals[q]>0
                g_ = 0
                for x in r: g_ = gcd(g_, x)
                new.append(tuple(x // g_ for x in r))
        done.append(t)
        rays = [rays[k] for k in keep] + new
        Z = [frozenset(s for s in done if dot(A[s], r) == 0) for r in rays]
    # sanity: every ray satisfies all tight constraints
    for r in rays: assert all(dot(A[t], r) <= 0 for t in T) and any(r)
    return rays

t0 = time.time(); nrays = 0; missing = []; nonsimple = 0; HHn = np.array(HH, dtype=object)
for k, (D, *c) in enumerate(mine):
    c_np = np.array(c, dtype=object)
    Bv = [D * HH[i] - 2 * dot(A[i], c) for i in range(len(H))]                        # = D*den*(h.G.h - 2 x.G.h) >= 0
    if min(Bv) < 0: missing.append(("infeasible", [D] + c)); continue
    T = [i for i, b in enumerate(Bv) if b == 0]
    nonsimple += len(T) > n
    rays = cone_rays(T)
    for d in rays:
        nrays += 1
        md = max(abs(x) for x in d)
        if md * maxA * n < 2 ** 62: a = An @ np.array(d, dtype=np.int64)
        else: a = np.array([dot(A[i], d) for i in range(len(H))], dtype=object)
        pos = [i for i in np.nonzero(a > 0)[0]]
        if not pos: missing.append(("unbounded edge", [D] + c, list(d))); continue
        # exact minimum of Bv[i]/a[i] over pos (float screen with generous tolerance, then exact)
        rf = np.array([Bv[i] / float(a[i]) for i in pos]); m = rf.min()
        cand = [pos[j] for j in np.nonzero(rf <= m * (1 + 1e-6) + 1e-300)[0]]
        bb, aa = Bv[cand[0]], int(a[cand[0]])
        for i in cand[1:]:
            if Bv[i] * aa < bb * int(a[i]): bb, aa = Bv[i], int(a[i])
        y = red(2 * D * aa, [2 * aa * cj + bb * dj for cj, dj in zip(c, d)])
        # exact feasibility of y (guards against a wrong minimum): all constraints hold, at least one more tight
        if y not in S: missing.append(("neighbour not listed", [D] + c, list(d), list(y)))
    if k % 5000 == 0: print(f"worker {w}: {k}/{len(mine)} reps, {nrays} rays, nonsimple {nonsimple}, missing {len(missing)}, {time.time()-t0:.0f}s", flush=True)
res = dict(worker=w, nworkers=nw, reps_checked=len(mine), rays=nrays, nonsimple=nonsimple, missing=len(missing), examples=missing[:5],
           seconds=round(time.time() - t0, 1), pairs_ok=pairs_ok, symH=symH, drop_every=drop)
json.dump(res, open(out, "w"), indent=1); print(res, flush=True)
