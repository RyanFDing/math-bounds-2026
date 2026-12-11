"""Method (a): exact LLL (Fractions, Gram-based) on the Gram of Gamma14, then exact Fincke-Pohst.

All arithmetic exact (Fraction / int).  Output: all nonzero v in Gamma14 (L14 coordinates) with v^T G v < 61,
written to SCR/enum_a.json.
"""
import json
import sys
import time
from fractions import Fraction as F
from math import floor

from common import load, mat, qf

SCR = "/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/"


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m) if A[i][k]), F(0)) for j in range(p)] for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def gso(B):
    """Gram-based Gram-Schmidt: returns mu (lower), bstar (norms of GS vectors)."""
    n = len(B)
    mu = [[F(0)] * n for _ in range(n)]
    bs = [F(0)] * n
    for i in range(n):
        for j in range(i):
            s = B[i][j]
            for k in range(j):
                s -= mu[j][k] * mu[i][k] * bs[k]
            mu[i][j] = s / bs[j]
        s = B[i][i]
        for k in range(i):
            s -= mu[i][k] ** 2 * bs[k]
        bs[i] = s
        if bs[i] <= 0:
            raise ValueError("Gram not positive definite")
    return mu, bs


def lll_gram(G0, delta=F(99, 100)):
    """Exact LLL on a Gram matrix. Returns integer unimodular T (rows) with T G0 T^T reduced."""
    n = len(G0)
    T = [[int(i == j) for j in range(n)] for i in range(n)]

    def gram(T):
        return matmul(matmul([[F(x) for x in r] for r in T], G0), transpose([[F(x) for x in r] for r in T]))

    B = gram(T)
    k = 1
    it = 0
    while k < n:
        it += 1
        mu, bs = gso(B)
        # size-reduce row k
        changed = False
        for j in range(k - 1, -1, -1):
            mu, bs = gso(B)
            q = round(mu[k][j])
            if q != 0:
                T[k] = [T[k][c] - q * T[j][c] for c in range(n)]
                B = gram(T)
                changed = True
        mu, bs = gso(B)
        if bs[k] >= (delta - mu[k][k - 1] ** 2) * bs[k - 1]:
            k += 1
        else:
            T[k], T[k - 1] = T[k - 1], T[k]
            B = gram(T)
            k = max(k - 1, 1)
    return T, B, it


def ldl_upper(B):
    """B = U^T diag(d) U with U unit upper triangular.  Q(x) = sum_i d_i (x_i + sum_{j>i} U[i][j] x_j)^2."""
    n = len(B)
    L = [[F(0)] * n for _ in range(n)]
    d = [F(0)] * n
    for i in range(n):
        for j in range(i):
            s = B[i][j]
            for k in range(j):
                s -= L[i][k] * L[j][k] * d[k]
            L[i][j] = s / d[j]
        s = B[i][i]
        for k in range(i):
            s -= L[i][k] ** 2 * d[k]
        d[i] = s
        assert d[i] > 0
    U = [[L[j][i] for j in range(n)] for i in range(n)]  # U = L^T
    return U, d


def fp_enum(B, bound):
    """All x in Z^n (including 0 and both signs) with x^T B x <= bound, exact.
    Enumeration from the last coordinate down; integer ranges found exactly (convexity of (x-c)^2)."""
    n = len(B)
    U, d = ldl_upper(B)
    out = []
    x = [0] * n
    nodes = [0]

    def rec(i, rem):
        # center c = -sum_{j>i} U[i][j] x_j
        c = F(0)
        Ui = U[i]
        for j in range(i + 1, n):
            if x[j]:
                c -= Ui[j] * x[j]
        r = rem / d[i]
        f = floor(c)
        # downwards from f
        xi = f
        while True:
            dd = (xi - c) ** 2
            if dd > r:
                break
            nodes[0] += 1
            x[i] = xi
            nrem = rem - d[i] * dd
            if i == 0:
                out.append(list(x))
            else:
                rec(i - 1, nrem)
            xi -= 1
        xi = f + 1
        while True:
            dd = (xi - c) ** 2
            if dd > r:
                break
            nodes[0] += 1
            x[i] = xi
            nrem = rem - d[i] * dd
            if i == 0:
                out.append(list(x))
            else:
                rec(i - 1, nrem)
            xi += 1
        x[i] = 0

    rec(n - 1, F(bound))
    return out, nodes[0]


def main():
    t0 = time.time()
    lat = load("lattice14.json")
    G = mat(lat["gram"])
    S = lat["sub"]
    n = len(G)
    SF = [[F(x) for x in r] for r in S]
    Gg = matmul(matmul(SF, G), transpose(SF))  # Gram of Gamma14 basis rows
    T, Gr, it = lll_gram(Gg)
    print("LLL iterations", it, "time", round(time.time() - t0, 1))
    print("reduced diag:", [str(Gr[i][i]) for i in range(n)])
    # sanity: T unimodular
    from check_sanity import det_frac
    dT = det_frac([[F(x) for x in r] for r in T])
    print("det T =", dT)
    assert abs(dT) == 1
    cutoff = F(61)
    xs, nodes = fp_enum(Gr, cutoff)
    print("FP nodes", nodes, "points with norm<=61 incl 0:", len(xs), "time", round(time.time() - t0, 1))
    # map to L14 coordinates: v = x T S
    TS = [[sum(T[i][k] * S[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    res = []
    eq61 = 0
    for x in xs:
        if not any(x):
            continue
        v = [sum(x[i] * TS[i][j] for i in range(n)) for j in range(n)]
        nv = qf(G, v)  # exact final norm test with the original G
        xr = qf(Gr, x)
        assert nv == xr
        if nv < cutoff:
            res.append((v, str(nv)))
        elif nv == cutoff:
            eq61 += 1
    print("nonzero v with v.v < 61:", len(res), " (v.v == 61:", eq61, ")")
    vs = set(tuple(v) for v, _ in res)
    assert all(tuple(-a for a in v) in vs for v in vs)
    from collections import Counter
    print("norm distribution:", sorted(Counter(F(s) for _, s in res).items()))
    json.dump({"vectors": [v for v, _ in res], "norms": [s for _, s in res], "eq61": eq61,
               "T": T, "nodes": nodes}, open(SCR + "enum_a.json", "w"))
    print("total time", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
