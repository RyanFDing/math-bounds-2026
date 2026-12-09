#!/usr/bin/env python3
"""Independent completeness check (review2 lead, written from the mathematics; no producer code used).

Enumerates the Delaunay tiling of a lattice L (Gram G in lattice coordinates, lattice = Z^n) modulo translations
(and modulo a finite group of lattice automorphisms fixing 0) by facet flips:
  * a Delaunay cell D = all lattice points on an empty sphere with centre c (rational), spanning R^n;
  * across a facet F (outward integer dual normal m, m.(d - f0) < 0 for d in D \\ F), the neighbouring cell has
    centre c + t G^{-1} m with t = min over lattice y with B(y) = m.(y - f0) > 0 of A(y)/(2B(y)),
    A(y) = |c - y|^2 - |c - f0|^2; the minimisers lie in the ball B(c1, r1) of any candidate, hence in
    f0 + {v : |v|^2 <= 4 r1^2}; this is checked against the precomputed short-vector list (exact).
Every Delaunay cell has its centre at a vertex of Vor(0) after translating one of its points to 0, and conversely,
so the Vor(0) vertices are exactly {c - s : s in D} over all cells D (mod translation) — no H (facet list) is used.
Completeness certificates computed here:
  (i)  closure: the search terminates, i.e. every facet of every cell found leads (by this same flip code) to a cell in
       the list; the facet-adjacency graph of a tiling is connected. Flip results are not stored, so (i) cannot be
       rechecked from the output alone;
  (ii) volume identity: sum over cell classes mod L of n! vol(D) (lattice coordinates, exact integers) = n! = n! covol.
       Valid ONLY IF every listed cell is a genuine Delaunay cell (then the cells have disjoint interiors and a missing
       class makes the sum fall short). Here the flip candidates are chosen with a float screen (margin 1e-7) and
       emptiness is inductive, not rechecked; review2/delcheck/ rechecks emptiness and volumes of all cells exactly.
Usage: deltile.py lattice.json OUT workers Nmax [symmetry.json]   (Nmax is required: squared radius of the short-vector list)
Runs (review2): E8: `deltile.py .../covrad/out/E8.covrad.json ../big/del_E8 1 4.2`;
  L9: `deltile.py .../covrad/outL9/lattice_L9.covrad.json ../big/del_L9 1 33/5`;
  L10: `deltile.py ../../prestige-geo/chrom/lattice_21609.json ../big/del_L10 2 36/5 W_21609.json` (cwd review2/delaunay).
Output: summary JSON (counts, exact max r^2, volume sum) and optionally the classes (pickle) for vertex-list comparison.
"""
import sys, json, time, pickle, random, itertools
from fractions import Fraction as Fr
from math import gcd, lcm, factorial
import numpy as np
import flint, ppl
from multiprocessing import Pool

def load(path):
    d = json.load(open(path)); n = d["n"]
    G = [[Fr(x) for x in r] for r in d["gram"]]
    return n, G

# ---------- exact helpers ----------
def mat_inv(G):
    n = len(G)
    M = flint.fmpq_mat(n, n, [flint.fmpq(x.numerator, x.denominator) for r in G for x in r])
    Mi = M.inv()
    return [[Fr(int(Mi[i, j].p), int(Mi[i, j].q)) for j in range(n)] for i in range(n)]

def qf(G, x, y):
    n = len(G)
    return sum(x[i] * G[i][j] * y[j] for i in range(n) for j in range(n) if G[i][j] != 0)

def nullvec(rows, n):
    """integer primitive generator of the 1-dim nullspace of integer rows (list of n-vectors)."""
    M = flint.fmpz_mat(len(rows), n, [int(v) for r in rows for v in r])
    X, r = M.nullspace()
    assert r == 1, ("nullspace dim", r)
    v = [int(X[i, 0]) for i in range(n)]
    g = 0
    for a in v: g = gcd(g, a)
    return [a // g for a in v]

def det_int(rows):
    n = len(rows)
    return int(flint.fmpz_mat(n, n, [int(v) for r in rows for v in r]).det())

def affrank(pts):
    p0 = pts[0]
    rows = [[a - b for a, b in zip(p, p0)] for p in pts[1:]]
    if not rows: return 0
    return flint.fmpz_mat(len(rows), len(rows[0]), [v for r in rows for v in r]).rank()

# ---------- short vectors (Fincke-Pohst, float with slack, exact filter) ----------
def short_vectors(G, N):
    n = len(G); Gf = np.array([[float(x) for x in r] for r in G])
    den = 1
    for r in G:
        for x in r: den = lcm(den, x.denominator)
    Gi = np.array([[int(x * den) for x in r] for r in G], dtype=object)
    Lc = np.linalg.cholesky(Gf)  # Gf = Lc Lc^T ; q(x) = |Lc^T x|^2
    R = Lc.T  # upper triangular
    out = []
    x = [0] * n
    Nf = float(N) * (1 + 1e-9) + 1e-9
    def rec(k, partial):  # fill x[k] given x[k+1..n-1]; partial = sum of squares of rows > k
        s = sum(R[k, j] * x[j] for j in range(k + 1, n))
        rem = Nf - partial
        if rem < 0: return
        rk = R[k, k]
        lo = int(np.ceil((-np.sqrt(rem) - s) / rk - 1e-9)); hi = int(np.floor((np.sqrt(rem) - s) / rk + 1e-9))
        for v in range(lo, hi + 1):
            x[k] = v
            t = rk * v + s
            p2 = partial + t * t
            if p2 > Nf: continue
            if k == 0: out.append(tuple(x))
            else: rec(k - 1, p2)
        x[k] = 0
    rec(n - 1, 0.0)
    Nn = Fr(N) * den
    res = []
    for v in out:
        if any(v):
            q = sum(v[i] * Gi[i][j] * v[j] for i in range(n) for j in range(n))
            if q <= Nn: res.append(v)
    return res

# ---------- worker state ----------
S = {}
def init(n, G, V, Nmax):
    S["n"] = n; S["G"] = G; S["Gi_inv"] = mat_inv(G)
    S["V"] = V; S["Va"] = np.array(V, dtype=np.int64)
    Gf = np.array([[float(x) for x in r] for r in G]); S["Gf"] = Gf
    S["VV"] = np.einsum("ij,jk,ik->i", S["Va"].astype(float), Gf, S["Va"].astype(float))
    S["Nmax"] = Fr(Nmax)

def flip(c, Fpts, m):
    """c: centre (Fractions), Fpts: points of the facet (int tuples), m: outward dual normal (ints).
    returns (new centre, new point set (sorted tuple), r2)."""
    n, G, Gi_inv = S["n"], S["G"], S["Gi_inv"]
    f0 = Fpts[0]
    e = [c[i] - f0[i] for i in range(n)]                           # c - f0
    Ge = [sum(G[i][j] * e[j] for j in range(n)) for i in range(n)]  # G (c - f0)
    Gef = np.array([float(x) for x in Ge])
    Va = S["Va"]
    B = Va @ np.array(m, dtype=np.int64)
    A = S["VV"] - 2.0 * (Va.astype(float) @ Gef)                    # |v|^2 - 2 v.G(c-f0), y = f0 + v
    pos = B > 0
    idx = np.nonzero(pos)[0]
    t = A[idx] / (2.0 * B[idx])
    tmin = t.min()
    cand = idx[t <= tmin + 1e-7 * (1 + abs(tmin))]
    best = None; arg = []
    for k in cand:
        v = S["V"][k]
        Ae = sum(v[i] * sum(G[i][j] * v[j] for j in range(n)) for i in range(n)) - 2 * sum(v[i] * Ge[i] for i in range(n))
        tk = Fr(Ae) / (2 * int(B[k]))
        if best is None or tk < best: best = tk; arg = [k]
        elif tk == best: arg.append(k)
    # safety: no float-missed candidate below the exact best (float error far below 1e-7 margin; assert anyway)
    assert best >= Fr(tmin) - Fr(1, 10**6)
    u = [sum(Gi_inv[i][j] * m[j] for j in range(n)) for i in range(n)]  # G^{-1} m
    c1 = [c[i] + best * u[i] for i in range(n)]
    d = [c1[i] - f0[i] for i in range(n)]
    r2 = qf(G, d, d)
    if 4 * r2 > S["Nmax"]:
        raise RuntimeError("short-vector list too small: 4 r^2 = %s > Nmax" % (4 * r2))
    new = set(Fpts)
    for k in arg:
        new.add(tuple(f0[i] + S["V"][k][i] for i in range(n)))
    # exact re-check: every new point at distance r2 from c1
    for p in new:
        dd = [c1[i] - p[i] for i in range(n)]
        assert qf(G, dd, dd) == r2
    return c1, tuple(sorted(new)), r2

def facets(pts):
    """facets of conv(pts) (full-dim, integer points): list of (point subset, outward normal m)."""
    n = S["n"]
    if len(pts) == n + 1:
        res = []
        for k in range(n + 1):
            Fp = [p for j, p in enumerate(pts) if j != k]
            m = nullvec([[a - b for a, b in zip(p, Fp[0])] for p in Fp[1:]], n)
            s = sum(m[i] * (pts[k][i] - Fp[0][i]) for i in range(n))
            assert s != 0
            if s > 0: m = [-a for a in m]
            res.append((Fp, m))
        return res
    X = [ppl.Variable(i) for i in range(n)]
    gs = ppl.Generator_System()
    for p in pts:
        gs.insert(ppl.point(sum((int(p[i]) * X[i] for i in range(n)), ppl.Linear_Expression(0))))
    P = ppl.C_Polyhedron(gs)
    res = []
    for con in P.minimized_constraints():
        assert con.is_inequality(), "cell not full-dimensional"
        a = [int(x) for x in con.coefficients()]; b = int(con.inhomogeneous_term())
        Fp = [p for p in pts if sum(a[i] * p[i] for i in range(n)) + b == 0]
        assert affrank(Fp) == n - 1
        res.append((Fp, [-x for x in a]))   # interior: a.x + b >= 0  ->  outward m = -a
    return res

def face_split(pts, dim):
    """facets of conv(pts) inside its affine hull (dim = its dimension), as point subsets."""
    n = S["n"]
    X = [ppl.Variable(i) for i in range(n)]
    gs = ppl.Generator_System()
    for p in pts:
        gs.insert(ppl.point(sum((int(p[i]) * X[i] for i in range(n)), ppl.Linear_Expression(0))))
    P = ppl.C_Polyhedron(gs)
    out = []
    for con in P.minimized_constraints():
        if con.is_equality(): continue
        a = [int(x) for x in con.coefficients()]; b = int(con.inhomogeneous_term())
        out.append([p for p in pts if sum(a[i] * p[i] for i in range(n)) + b == 0])
    return out

def triangulate(pts, dim):
    """pulling triangulation of conv(pts) (affine dimension dim): list of simplices (tuples of dim+1 points)."""
    if len(pts) == dim + 1: return [tuple(pts)]
    v = min(pts)
    res = []
    for Fp in face_split(pts, dim):
        if v in Fp: continue
        for T in triangulate(Fp, dim - 1): res.append((v,) + T)
    return res

def volume(pts):
    n = S["n"]
    if len(pts) == n + 1:
        return abs(det_int([[a - b for a, b in zip(p, pts[0])] for p in pts[1:]]))
    tot = 0
    for T in triangulate(list(pts), n):
        tot += abs(det_int([[a - b for a, b in zip(p, T[0])] for p in T[1:]]))
    return tot

def process(item):
    """item = (centre, pts). returns (volume, [(new centre, new pts, r2) per facet], nfacets)."""
    c, pts = item
    fs = facets(list(pts))
    out = []
    for Fp, m in fs:
        out.append(flip(c, Fp, m))
    return volume(pts), out, len(fs)

# ---------- canonical keys ----------
def frac_key(c):
    return tuple(x - (x.numerator // x.denominator) for x in c)

def apply(g, x):
    n = len(x)
    return [sum(g[i][j] * x[j] for j in range(n)) for i in range(n)]

def main():
    LAT, OUT = sys.argv[1], sys.argv[2]
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    Nmax = Fr(sys.argv[4]) if len(sys.argv) > 4 else None
    symfile = sys.argv[5] if len(sys.argv) > 5 else None
    n, G = load(LAT)
    import os; os.makedirs(OUT, exist_ok=True)
    log = open(f"{OUT}/log.txt", "a")
    def say(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
    t0 = time.time()
    V = short_vectors(G, Nmax)
    say("short vectors |v|^2 <=", Nmax, ":", len(V), "%.1fs" % (time.time() - t0))
    # group: list of integer matrices g with g^T G g = G (acting on columns); always contains I and -I
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    gens = [[[-x for x in r] for r in I]]
    if symfile:
        gens += json.load(open(symfile))
    for g in gens:
        gt = [[g[j][i] for j in range(n)] for i in range(n)]
        GG = [[sum(gt[i][k] * G[k][l] * g[l][j] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
        assert GG == G, "generator is not an isometry"
        assert abs(det_int(g)) == 1
    grp = {tuple(map(tuple, I))}
    frontier = [tuple(map(tuple, I))]
    while frontier:
        nf = []
        for a in frontier:
            for g in gens:
                p = tuple(tuple(sum(g[i][k] * a[k][j] for k in range(n)) for j in range(n)) for i in range(n))
                if p not in grp: grp.add(p); nf.append(p)
        frontier = nf
    grp = [list(map(list, g)) for g in grp]
    say("group order", len(grp))
    def canon(c):
        keys = {frac_key(apply(g, c)) for g in grp}
        return min(keys), len(keys)
    init(n, G, V, Nmax)
    # ---- start cell: grow an empty sphere from a generic point near 0 ----
    rnd = random.Random(12345)
    c = [Fr(rnd.randint(-1000, 1000), 100000) for _ in range(n)]
    for v in V:  # 0 must be the unique nearest lattice point to c (exact)
        assert qf(G, v, v) - 2 * qf(G, list(v), c) > 0
    T = [tuple([0] * n)]
    while affrank(T) < n:
        rows = [[a - b for a, b in zip(p, T[0])] for p in T[1:]]
        if rows:
            M = flint.fmpz_mat(len(rows), n, [v for r in rows for v in r]); X, r = M.nullspace()
            basis = [[int(X[i, k]) for i in range(n)] for k in range(r)]
            co = [rnd.randint(-50, 50) for _ in basis]
            m = [sum(a * b[i] for a, b in zip(co, basis)) for i in range(n)]
        else:
            m = [rnd.randint(-50, 50) for _ in range(n)]
        c, Tn, r2 = flip(c, T, m)
        assert len(Tn) > len(T)
        T = list(Tn)
    say("start cell:", len(T), "points, r2 =", r2)
    key, osz = canon(c)
    classes = {key: (c, tuple(sorted(T)), r2, osz)}
    todo = [key]
    level = 0; nflips = 0; volsum = 0; vertsum = 0; maxr2 = Fr(0); vols = {}
    pool = Pool(W, initializer=init, initargs=(n, G, V, Nmax)) if W > 1 else None
    while todo:
        level += 1
        items = [(classes[k][0], classes[k][1]) for k in todo]
        res = pool.map(process, items, chunksize=64) if pool else list(map(process, items))
        new = []
        for k, (vol, outs, nfac) in zip(todo, res):
            c0, pts, r2, osz = classes[k]
            vols[k] = vol
            volsum += osz * vol; vertsum += osz * len(pts); maxr2 = max(maxr2, r2)
            nflips += nfac
            for c1, pts1, r21 in outs:
                k1, o1 = canon(c1)
                if k1 not in classes:
                    classes[k1] = (c1, pts1, r21, o1); new.append(k1)
        say("level %d: processed %d, new %d, classes %d, vol so far %d / %d, vor-vertices so far %d, %.0fs" %
            (level, len(todo), len(new), len(classes), volsum, factorial(n), vertsum, time.time() - t0))
        todo = new
    nclasses_mod_L = sum(v[3] for v in classes.values())
    argmax = sum(1 for v in classes.values() if v[2] == maxr2)
    summ = {"lattice": LAT, "n": n, "Nmax": str(Nmax), "short_vectors": len(V), "group_order": len(grp),
            "orbits": len(classes), "classes_mod_L": nclasses_mod_L, "facet_flips": nflips,
            "vor0_vertices": vertsum, "volume_sum_normalised": volsum, "n_factorial": factorial(n),
            "volume_identity_ok": volsum == factorial(n), "max_r2": str(maxr2), "max_r2_float": float(maxr2),
            "orbits_attaining_max": argmax,
            "cells_by_size": {str(s): sum(1 for v in classes.values() if len(v[1]) == s) for s in sorted({len(v[1]) for v in classes.values()})},
            "seconds": round(time.time() - t0, 1)}
    say(json.dumps(summ, indent=1))
    json.dump(summ, open(f"{OUT}/summary.json", "w"), indent=1)
    with open(f"{OUT}/classes.pkl", "wb") as f:
        pickle.dump({"grp": grp, "classes": {k: (v[0], v[1], v[2], v[3], vols[k]) for k, v in classes.items()}}, f)

if __name__ == "__main__":
    main()
