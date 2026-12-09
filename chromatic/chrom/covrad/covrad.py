#!/usr/bin/env python3
"""covrad.py - exact covering radius (squared) of a lattice given by a rational Gram matrix.

usage: python3 covrad.py LATTICE.json --out DIR [--max-norm X] [--threads 2] [--no-vertices]

LATTICE.json : {"n": n, "gram": [[fraction strings]], ...}

Method (all arithmetic exact: gmpy2 rationals / Python ints / Normaliz big integers)
 1. exact LLL on the Gram matrix (only to make the enumeration fast; all output is in the ORIGINAL basis).
 2. exact Fincke-Pohst enumeration (rational LDL^T, exact tests) of all lattice vectors of norm <= B.
    B is increased until every nonzero class of L/2L contains a vector of norm <= B (then the minimal
    vectors of every class are known exactly).  Voronoi-relevant vectors = classes with exactly two
    minimal vectors +-v.  (With --max-norm X the bound B is capped at X: then the facet set may be a
    proper subset and the result is only an UPPER bound.)
 3. polytope P = {c : 2 c^T G h <= h^T G h for the chosen h}  (lattice coordinates c, x = sum c_i b_i).
    Any set of lattice vectors h gives P containing the Voronoi cell, so max_{vertices of P} c^T G c >= R^2.
    Vertices of P = extreme rays of the cone {(c,t): t h^T G h - 2 c^T G h >= 0}, computed exactly by Normaliz.
 4. exact maximum of c^T G c over all vertices.
Outputs  DIR/<name>.covrad.json  and  DIR/<name>.vertices.txt.xz
"""
import sys, os, json, time, math, argparse, lzma
from fractions import Fraction as Fr
from math import gcd
import gmpy2
from gmpy2 import mpq, mpz

T0 = time.time()


def log(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


# ---------------------------------------------------------------- exact LLL on a Gram matrix
def lll_gram(G):
    """G: n x n list of mpq (positive definite). Returns U (list of integer row vectors = new basis in old coords)."""
    n = len(G)
    U = [[int(i == j) for j in range(n)] for i in range(n)]

    def ipm():
        GU = [[sum(G[a][b] * U[j][b] for b in range(n)) for a in range(n)] for j in range(n)]
        return [[sum(U[i][a] * GU[j][a] for a in range(n)) for j in range(n)] for i in range(n)]

    def gso():
        ip = ipm()
        mu = [[mpq(0)] * n for _ in range(n)]
        Bn = [mpq(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (ip[i][j] - sum(mu[j][k] * mu[i][k] * Bn[k] for k in range(j))) / Bn[j]
            Bn[i] = ip[i][i] - sum(mu[i][k] ** 2 * Bn[k] for k in range(i))
        return mu, Bn

    k = 1
    mu, Bn = gso()
    it = 0
    while k < n:
        it += 1
        for j in range(k - 1, -1, -1):
            q = int(gmpy2.rint_round(mu[k][j])) if False else int(math.floor(mu[k][j] + mpq(1, 2)))
            if q:
                U[k] = [a - q * b for a, b in zip(U[k], U[j])]
                mu, Bn = gso()
        if Bn[k] >= (mpq(3, 4) - mu[k][k - 1] ** 2) * Bn[k - 1]:
            k += 1
        else:
            U[k], U[k - 1] = U[k - 1], U[k]
            mu, Bn = gso()
            k = max(k - 1, 1)
    return U


# ---------------------------------------------------------------- exact Fincke-Pohst
def ldl(G):
    """x^T G x = sum_i q[i][i] (x_i + sum_{j>i} q[i][j] x_j)^2, exact."""
    n = len(G)
    q = [[mpq(G[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                q[k][l] = q[k][l] - q[k][i] * q[i][l]
    return q


def enum_short(G, B):
    """all integer x != 0 with x^T G x <= B (exactly), G list of mpq. Returns list of tuples (both signs)."""
    n = len(G)
    q = ldl(G)
    qd = [q[i][i] for i in range(n)]
    qf = [float(v) for v in qd]
    out = []
    x = [0] * n
    B = mpq(B)

    def rec(i, T):
        # T = remaining budget (mpq)
        c = mpq(0)
        for j in range(i + 1, n):
            if x[j]:
                c += q[i][j] * x[j]
        r = T / qd[i]
        cf = float(c)
        sr = math.sqrt(max(float(r), 0.0))
        lo = int(math.floor(-cf - sr)) - 1
        hi = int(math.ceil(-cf + sr)) + 1
        for xi in range(lo, hi + 1):
            d = (xi + c)
            d2 = d * d
            if d2 <= r:
                x[i] = xi
                if i == 0:
                    if any(x):
                        out.append(tuple(x))
                else:
                    rec(i - 1, T - qd[i] * d2)
        x[i] = 0

    rec(n - 1, B)
    return out


# ---------------------------------------------------------------- relevant vectors
def relevant_vectors(Gq, max_norm=None):
    """Gq: Gram as mpq. Returns dict with relevant vectors (original coordinates), coverage info."""
    n = len(Gq)
    U = lll_gram(Gq)
    Gr = [[sum(U[i][a] * Gq[a][b] * U[j][b] for a in range(n) for b in range(n)) for j in range(n)] for i in range(n)]
    log("LLL done; reduced diagonal:", [float(Gr[i][i]) for i in range(n)])
    B = max(Gr[i][i] for i in range(n))
    ncls = 2 ** n - 1
    capped = False
    while True:
        if max_norm is not None and B >= max_norm:
            B = mpq(max_norm)
            capped = True
        vecs = enum_short(Gr, B)
        classes = {}
        for v in vecs:
            key = tuple(a & 1 for a in v)
            if not any(key):
                continue
            nv = sum(v[a] * Gr[a][b] * v[b] for a in range(n) for b in range(n))
            cur = classes.get(key)
            if cur is None or nv < cur[0]:
                classes[key] = [nv, [v]]
            elif nv == cur[0]:
                cur[1].append(v)
        log("enumeration bound B=%.6f: %d vectors, %d/%d classes of L/2L covered" % (float(B), len(vecs), len(classes), ncls))
        if len(classes) == ncls or capped:
            break
        B = B * mpq(5, 4)
    rel = []
    hist = {}
    for key, (nv, vs) in classes.items():
        hist[len(vs)] = hist.get(len(vs), 0) + 1
        if len(vs) == 2:
            for v in vs:
                rel.append(tuple(sum(v[i] * U[i][a] for i in range(n)) for a in range(n)))
    rel.sort()
    maxmin = max(c[0] for c in classes.values())
    minnorm = min(c[0] for c in classes.values())
    return dict(rel=rel, all_classes=(len(classes) == ncls), B=B, max_class_min=maxmin, min_norm=minnorm,
                class_hist=hist, n_enum=len(vecs))


# ---------------------------------------------------------------- main computation
def frac_str(x):
    x = mpq(x)
    return "%d/%d" % (x.numerator, x.denominator) if x.denominator != 1 else "%d" % x.numerator


def compute(Gfr, name, outdir, max_norm=None, threads=2, write_vertices=True, facets=None):
    import PyNormaliz
    import numpy as np
    n = len(Gfr)
    Gq = [[mpq(x.numerator, x.denominator) for x in row] for row in Gfr]
    D = 1
    for row in Gfr:
        for x in row:
            D = D * x.denominator // gcd(D, x.denominator)
    Gi = [[int(x * D) for x in row] for row in Gfr]  # integer Gram, G = Gi / D
    for i in range(n):
        for j in range(n):
            assert Gi[i][j] == Gi[j][i]
    res = dict(name=name, n=n, gram=[[str(x) for x in row] for row in Gfr], gram_common_denominator=str(D))
    t1 = time.time()
    if facets is None:
        rv = relevant_vectors(Gq, max_norm)
        rel = rv["rel"]
        res.update(all_classes_covered=rv["all_classes"], enumeration_bound=frac_str(rv["B"]),
                   max_over_classes_of_min_norm=frac_str(rv["max_class_min"]), min_norm=frac_str(rv["min_norm"]),
                   class_size_histogram={str(k): v for k, v in sorted(rv["class_hist"].items())},
                   n_enumerated=rv["n_enum"])
        log("relevant vectors: %d ; min norm %s ; class-size histogram %s" % (len(rel), frac_str(rv["min_norm"]), rv["class_hist"]))
    else:
        rel = [tuple(h) for h in facets]
        res.update(all_classes_covered=False)
    res["time_relevant_s"] = round(time.time() - t1, 2)
    m = len(rel)
    # inequalities  t * hGh - 2 (Gh).c >= 0   (integer, primitive)
    ineq = []
    for h in rel:
        Gh = [sum(Gi[a][b] * h[b] for b in range(n)) for a in range(n)]
        hGh = sum(h[a] * Gh[a] for a in range(n))
        row = [-2 * g for g in Gh] + [hGh]
        g0 = 0
        for v in row:
            g0 = gcd(g0, v)
        ineq.append([v // g0 for v in row])
    t2 = time.time()
    PyNormaliz.NmzSetNumberOfNormalizThreads(threads)
    cone = PyNormaliz.Cone(inequalities=ineq)
    cone.Compute("ExtremeRays", "SupportHyperplanes")
    rays = cone.ExtremeRays()
    supp = cone.SupportHyperplanes()
    del cone
    tn = time.time() - t2
    N = len(rays)
    log("Normaliz: %d extreme rays, %d irredundant facets (of %d inequalities) in %.1fs" % (N, len(supp), m, tn))
    res.update(n_inequalities=m, n_facets=len(supp), n_vertices=N, time_normaliz_s=round(tn, 2))
    bad = sum(1 for r in rays if r[n] <= 0)
    if bad:
        res["error"] = "polytope unbounded: %d rays with t<=0" % bad
        log(res["error"])
        return res
    # exact norms: norm = c^T Gi c / (D t^2)
    t3 = time.time()
    maxabs = max(max(abs(v) for v in r) for r in rays)
    maxG = max(abs(v) for row in Gi for v in row)
    maxA = max(abs(v) for row in ineq for v in row)
    R = np.array(rays, dtype=object)
    if maxabs * maxabs * maxG * n * n < 2 ** 62:
        Rn = R.astype(np.int64)
        Ga = np.array(Gi, dtype=np.int64)
        num = np.einsum("ij,ij->i", Rn[:, :n] @ Ga, Rn[:, :n])
        num = [int(v) for v in num]
        res["norm_arithmetic"] = "int64 (overflow-safe bound checked)"
    else:
        Ga = np.array(Gi, dtype=object)
        C = R[:, :n]
        num = list((C.dot(Ga) * C).sum(axis=1))
        res["norm_arithmetic"] = "python big integers"
    best = None
    besti = -1
    for i in range(N):
        t = rays[i][n]
        v = mpq(num[i], t * t)
        if best is None or v > best:
            best, besti = v, i
    R2 = best / D
    res["R2_upper"] = frac_str(R2)
    res["R2_upper_float"] = float(R2)
    tt = rays[besti][n]
    res["vertex_max"] = [frac_str(mpq(c, tt)) for c in rays[besti][:n]]
    res["time_norms_s"] = round(time.time() - t3, 2)
    log("R2_upper = %s = %.12f" % (res["R2_upper"], float(R2)))
    # distinct norms histogram (exact)
    hist = {}
    for i in range(N):
        t = rays[i][n]
        k = mpq(num[i], t * t * D)
        hist[k] = hist.get(k, 0) + 1
    top = sorted(hist.items(), reverse=True)
    res["n_distinct_vertex_norms"] = len(top)
    res["top_vertex_norms"] = [[frac_str(k), c] for k, c in top[:10]]
    # tight facet counts
    t4 = time.time()
    A = np.array(ineq, dtype=object)
    if maxabs * maxA * (n + 1) < 2 ** 62:
        Ai = A.astype(np.int64).T.copy()
        Ri = R.astype(np.int64)
        cnt = np.zeros(N, dtype=np.int64)
        ch = max(1, 20_000_000 // max(m, 1))
        for s in range(0, N, ch):
            cnt[s:s + ch] = ((Ri[s:s + ch] @ Ai) == 0).sum(axis=1)
            assert ((Ri[s:s + ch] @ Ai) >= 0).all()
        res["tight_count_arithmetic"] = "exact int64; all vertices verified feasible"
    else:
        Af = A.astype(np.float64).T.copy()
        Rf = R.astype(np.float64)
        Rf = Rf / np.abs(Rf).max(axis=1, keepdims=True)
        Af = Af / np.abs(Af).max(axis=0, keepdims=True)
        cnt = np.zeros(N, dtype=np.int64)
        ch = max(1, 20_000_000 // max(m, 1))
        for s in range(0, N, ch):
            cnt[s:s + ch] = (np.abs(Rf[s:s + ch] @ Af) < 1e-9).sum(axis=1)
        res["tight_count_arithmetic"] = "float64 tolerance 1e-9 (NUMERIC only)"
    res["n_nonsimple_vertices"] = int((cnt > n).sum())
    res["min_tight"] = int(cnt.min())
    res["max_tight"] = int(cnt.max())
    res["time_tight_s"] = round(time.time() - t4, 2)
    log("non-simple vertices: %d ; tight counts min %d max %d" % (res["n_nonsimple_vertices"], cnt.min(), cnt.max()))
    # exactness statement
    exact = bool(res.get("all_classes_covered")) and max_norm is None
    res["R2_is_exact"] = exact
    res["facet_vectors"] = [list(h) for h in rel]
    res["irredundant_facets_normaliz"] = len(supp)
    res["statement"] = (
        "R^2 <= R2_upper is certified by: every facet vector h is an integer vector (a lattice vector), so the polytope "
        "P={c: 2cGh<=hGh} contains the Voronoi cell; Normaliz (exact arithmetic) computed all vertices of P; the maximum of "
        "cGc over them was taken exactly. " +
        ("R^2 = R2_upper exactly, because all classes of L/2L were enumerated exactly, so the facet set contains all "
         "Voronoi-relevant vectors and P is the Voronoi cell." if exact else
         "Equality is NOT claimed (facet set possibly incomplete)."))
    res["time_total_s"] = round(time.time() - T0, 2)
    os.makedirs(outdir, exist_ok=True)
    if write_vertices:
        t5 = time.time()
        fn = os.path.join(outdir, name + ".vertices.txt.xz")
        with lzma.open(fn, "wt", preset=1) as f:
            f.write("# vertices of the polytope, lattice coordinates; each line: t c1 ... cn  meaning vertex = (c1..cn)/t ; x = sum c_i b_i\n")
            buf = []
            for r in rays:
                buf.append("%d %s\n" % (r[n], " ".join(map(str, r[:n]))))
                if len(buf) >= 100000:
                    f.write("".join(buf)); buf = []
            f.write("".join(buf))
        res["vertices_file"] = os.path.basename(fn)
        res["time_write_vertices_s"] = round(time.time() - t5, 2)
    with open(os.path.join(outdir, name + ".covrad.json"), "w") as f:
        json.dump(res, f, indent=1)
    log("wrote", os.path.join(outdir, name + ".covrad.json"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("lattice")
    ap.add_argument("--out", default=".")
    ap.add_argument("--max-norm", default=None, help="cap on the norm of facet vectors (rational, e.g. 13/2); result is then only an upper bound")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--no-vertices", action="store_true")
    ap.add_argument("--name", default=None)
    a = ap.parse_args()
    d = json.load(open(a.lattice))
    G = [[Fr(str(x)) for x in row] for row in d["gram"]]
    name = a.name or os.path.basename(a.lattice).rsplit(".json", 1)[0]
    mn = Fr(a.max_norm) if a.max_norm else None
    res = compute(G, name, a.out, max_norm=mn, threads=a.threads, write_vertices=not a.no_vertices)
    print(json.dumps({k: v for k, v in res.items() if k not in ("facet_vectors", "gram")}, indent=1))


if __name__ == "__main__":
    main()
