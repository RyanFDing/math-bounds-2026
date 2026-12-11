#!/usr/bin/env python3
"""review4/lemma (subagent L): exact checks of the inputs to Lemmas C/D for chi(R^14) <= 3720087.

Written independently from SPEC14.md (no producer/verifier code read). Pure Python Fractions/ints.
Steps:
  2. Schur complement S of the 2x2 layer block; recompute c13, c14; c_l3 = c13 + c14 (short third edge).
  3. Every deep centre z of k12_holes.json satisfies G12 z in Z^12 (z in K12*).
  4. dist(c_l, K12*)^2 exactly, by exhaustive Fincke-Pohst enumeration with exact rational arithmetic.
Output: JSON with exact results to argv[2] (default: stdout only).
"""
import json, sys, itertools
from fractions import Fraction as F

ROOT = sys.argv[1] if len(sys.argv) > 1 else "/home/user/idea-loop/r12/records/chi14"
OUT = sys.argv[2] if len(sys.argv) > 2 else None


def fr(s):
    return F(s)


def mat_inv(A):
    n = len(A)
    M = [list(map(F, row)) + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def det(A):
    n = len(A)
    M = [list(map(F, row)) for row in A]
    d = F(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d


def matvec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def qf(Q, v):
    return sum(v[i] * sum(Q[i][j] * v[j] for j in range(len(v))) for i in range(len(v)))


def ldl(Q):
    """Exact Q = L D L^T, L unit lower triangular. Returns (L, D)."""
    n = len(Q)
    L = [[F(0)] * n for _ in range(n)]
    D = [F(0)] * n
    for j in range(n):
        D[j] = Q[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j))
        assert D[j] > 0, "not positive definite"
        L[j][j] = F(1)
        for i in range(j + 1, n):
            L[i][j] = (Q[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    return L, D


def int_range_exact(center, bound, q):
    """All integers m with q*(m-center)^2 <= bound (q>0, exact). Walk outward from floor(center)."""
    if bound < 0:
        return []
    # (m - center)^2 is strictly increasing for m >= center and for decreasing m < center,
    # so walking outward from ceil(center) in both directions and stopping at the first failure is exhaustive.
    res = []
    m0 = -((-center.numerator) // center.denominator)  # ceil(center)
    m = m0
    while q * (m - center) ** 2 <= bound:
        res.append(m)
        m += 1
    m = m0 - 1
    while q * (m - center) ** 2 <= bound:
        res.append(m)
        m -= 1
    return res


def fincke_pohst(Q, t, R2):
    """All integer m with (m - t)^T Q (m - t) <= R2. Exact and exhaustive.
    With Q = L D L^T: (m-t)^T Q (m-t) = sum_j D[j] * (y_j + sum_{i>j} L[i][j] y_i)^2, y = m - t.
    Enumerate j = n-1 down to 0; at level j, y_j + s_j where s_j = sum_{i>j} L[i][j] y_i is known, so
    m_j ranges over integers with D[j] (m_j - t_j + s_j)^2 <= remaining budget."""
    n = len(Q)
    L, D = ldl(Q)
    sols = []
    y = [F(0)] * n
    m = [0] * n
    nodes = [0]

    def rec(j, budget):
        nodes[0] += 1
        s = sum(L[i][j] * y[i] for i in range(j + 1, n))
        center = t[j] - s  # m_j - t_j + s = m_j - center
        for mj in int_range_exact(center, budget, D[j]):
            yj = mj - t[j]
            used = D[j] * (yj + s) ** 2
            m[j] = mj
            y[j] = yj
            if j == 0:
                sols.append((budget - used, list(m)))
            else:
                rec(j - 1, budget - used)
        y[j] = F(0)

    rec(n - 1, R2)
    # convert to actual values
    out = []
    for _, mm in sols:
        v = [mi - ti for mi, ti in zip(mm, t)]
        out.append((qf(Q, v), mm))
    out.sort()
    return out, nodes[0]


def main():
    lat = json.load(open(f"{ROOT}/lattice14.json"))
    G = [[fr(x) for x in row] for row in lat["gram"]]
    n = len(G)
    assert n == 14 and all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
    G12 = [row[:12] for row in G[:12]]
    assert all(x.denominator == 1 for row in G12 for x in row)
    holes = json.load(open(f"{ROOT}/k12_holes.json"))
    Gh = [[fr(x) for x in row] for row in holes["gram"]]
    res = {}
    res["gram12_equals_holes_gram"] = (Gh == G12)
    res["det_G12"] = str(det(G12))
    res["min_diag_G12"] = str(min(G12[i][i] for i in range(12)))
    G12i = mat_inv(G12)
    # Step 2: Schur complement
    B = [[G[i][12], G[i][13]] for i in range(12)]  # 12x2
    S = [[G[12 + a][12 + b] - sum(B[i][a] * sum(G12i[i][j] * B[j][b] for j in range(12)) for i in range(12))
          for b in range(2)] for a in range(2)]
    tau2 = F(lat["tau2"])
    res["S"] = [[str(x) for x in row] for row in S]
    res["S_equals_tau2_tri"] = (S == [[tau2, -tau2 / 2], [-tau2 / 2, tau2]])
    res["tau2"] = str(tau2)
    # norms of projections of b13+b14 and b13-b14
    res["proj_norm_b13_plus_b14"] = str(S[0][0] + S[1][1] + 2 * S[0][1])
    res["proj_norm_b13_minus_b14"] = str(S[0][0] + S[1][1] - 2 * S[0][1])
    c13 = matvec(G12i, [B[i][0] for i in range(12)])
    c14 = matvec(G12i, [B[i][1] for i in range(12)])
    res["c13"] = [str(x) for x in c13]
    res["c14"] = [str(x) for x in c14]
    res["c13_matches_file"] = (c13 == [fr(x) for x in lat["c13"]])
    res["c14_matches_file"] = (c14 == [fr(x) for x in lat["c14"]])
    c3 = [a + b for a, b in zip(c13, c14)]
    res["c_l3"] = [str(x) for x in c3]
    # consistency: G[l][l] - c^T G12 c = tau2 for each edge
    for name, c, gll in (("b13", c13, G[12][12]), ("b14", c14, G[13][13]),
                         ("b13+b14", c3, G[12][12] + G[13][13] + 2 * G[12][13])):
        res[f"vertical_norm_{name}"] = str(gll - qf(G12, c))
    # det of full gram, consistency
    res["det_G14"] = str(det(G))
    res["det_G14_over_det_G12_times_detS"] = str(det(G) / (det(G12) * det(S)))
    # sub index
    sub = lat["sub"]
    res["det_sub"] = str(det(sub))
    # Step 3: deep centres
    deep = [t for t in holes["types"] if t["name"] == "deep"]
    assert len(deep) == 1
    dt = deep[0]
    den = dt["den"]
    cents = dt["centres"]
    bad = 0
    distinct = set()
    for a in cents:
        z = [F(x, den) for x in a]
        Gz = matvec(G12, z)
        if any(x.denominator != 1 for x in Gz):
            bad += 1
        distinct.add(tuple(x % den for x in a))
    res["deep_count"] = len(cents)
    res["deep_r2"] = dt["r2"]
    res["deep_not_in_dual"] = bad
    res["deep_distinct_mod_K12"] = len(distinct)
    # header-only info about the other types
    res["types"] = [(t["name"], t["r2"], t["den"]) for t in holes["types"]]
    rs = [F(t["r2"]) for t in holes["types"]]
    Rd2 = max(rs)
    Rs2 = max(r for r in rs if r != Rd2)
    res["Rd2"] = str(Rd2)
    res["Rs2"] = str(Rs2)
    # also: index of K12 in K12* = det G12; dual Gram = G12^{-1}
    res["G12inv_denominators"] = sorted({x.denominator for row in G12i for x in row})
    # Step 4: dist(c_l, K12*)^2 = min_{m in Z^12} (t - m)^T G12^{-1} (t - m), t = G12 c_l
    dists = {}
    for name, c in (("b13", c13), ("b14", c14), ("b13+b14", c3)):
        t = matvec(G12, c)
        # first a heuristic upper bound: nearest integer rounding of t, then improve with small search
        m0 = [round(x) for x in t]
        best = qf(G12i, [a - b for a, b in zip(t, m0)])
        # Enumerate exhaustively with radius = best (rigorous: m0 is a candidate, so the min is <= best).
        sols, nodes = fincke_pohst(G12i, t, best)
        mn = sols[0][0]
        argmins = [mm for v, mm in sols if v == mn]
        # point x = G12^{-1} m in K12 coords
        dists[name] = {
            "t=G12*c": [str(x) for x in t],
            "rounding_bound": str(best),
            "enumerated_points": len(sols),
            "fp_nodes": nodes,
            "dist2": str(mn),
            "dist2_float": float(mn),
            "n_minimisers": len(argmins),
            "a_minimiser_m": argmins[0],
            "second_smallest": str(next((v for v, _ in sols if v > mn), None)),
        }
        # verify independently: the minimiser's distance via K12 coordinates
        x = matvec(G12i, argmins[0])
        dd = qf(G12, [a - b for a, b in zip(c, x)])
        assert dd == mn
    res["dist_to_dual"] = dists
    s = json.dumps(res, indent=1)
    print(s)
    if OUT:
        open(OUT, "w").write(s + "\n")


if __name__ == "__main__":
    main()
