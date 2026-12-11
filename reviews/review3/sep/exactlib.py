"""Exact helpers (review3/sep, own code). Fractions only; no floats in any decision."""
from fractions import Fraction as F
import json, math

DATA = '/home/user/idea-loop/prestige-geo/chrom/'


def fr(s):
    return F(s)


def load(path):
    with open(DATA + path) as f:
        return json.load(f)


def gram_of(m):
    return [[fr(x) for x in row] for row in m]


def ip(a, G, b):
    n = len(a)
    s = F(0)
    for i in range(n):
        if a[i]:
            Gi = G[i]
            t = F(0)
            for j in range(n):
                if b[j]:
                    t += Gi[j] * b[j]
            s += a[i] * t
    return s


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum((A[i][k] * B[k][j] for k in range(m)), F(0)) for j in range(p)] for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def congruence(S, G):
    """S G S^T"""
    return matmul(matmul(S, G), transpose(S))


def det_frac(A):
    """exact determinant by Gaussian elimination over Q"""
    n = len(A)
    M = [[F(x) for x in r] for r in A]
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
            if M[r][c]:
                f = M[r][c] / M[c][c]
                for k in range(c, n):
                    M[r][k] -= f * M[c][k]
    return d


def leading_minors(A):
    return [det_frac([r[:k] for r in A[:k]]) for k in range(1, len(A) + 1)]


def solve(A, b):
    """solve A x = b exactly (A square nonsingular)"""
    n = len(A)
    M = [[F(x) for x in A[i]] + [F(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c] / M[c][c]
                for k in range(c, n + 1):
                    M[r][k] -= f * M[c][k]
    return [M[i][n] / M[i][i] for i in range(n)]


def inverse(A):
    n = len(A)
    cols = [solve(A, [F(int(i == j)) for i in range(n)]) for j in range(n)]
    return transpose(cols)


def gso(G):
    """Gram-Schmidt data of a Gram matrix: mu[i][j] (j<i), Bn[i] = |b_i*|^2 (exact)."""
    n = len(G)
    mu = [[F(0)] * n for _ in range(n)]
    Bn = [F(0)] * n
    r = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            r[i][j] = G[i][j] - sum((mu[j][l] * r[i][l] for l in range(j)), F(0))
            mu[i][j] = r[i][j] / Bn[j]
        Bn[i] = G[i][i] - sum((mu[i][l] * r[i][l] for l in range(i)), F(0))
        mu[i][i] = F(1)
    return mu, Bn


def nearest_int(x):
    return math.floor(x + F(1, 2))


def lll_gram(G0, delta=F(3, 4)):
    """Own exact LLL on a rational Gram matrix. Returns (T, G) with G = T G0 T^T, T unimodular integer."""
    n = len(G0)
    G = [list(r) for r in G0]
    T = [[int(i == j) for j in range(n)] for i in range(n)]

    def rowop(k, j, r):  # b_k -= r b_j
        T[k] = [T[k][i] - r * T[j][i] for i in range(n)]
        for i in range(n):
            G[k][i] -= r * G[j][i]
        for i in range(n):
            G[i][k] -= r * G[i][j]

    def swap(k):
        T[k], T[k - 1] = T[k - 1], T[k]
        G[k], G[k - 1] = G[k - 1], G[k]
        for row in G:
            row[k], row[k - 1] = row[k - 1], row[k]

    k = 1
    it = 0
    while k < n:
        it += 1
        for j in range(k - 1, -1, -1):
            mu, Bn = gso(G)
            r = nearest_int(mu[k][j])
            if r:
                rowop(k, j, r)
        mu, Bn = gso(G)
        if Bn[k] >= (delta - mu[k][k - 1] ** 2) * Bn[k - 1]:
            k += 1
        else:
            swap(k)
            k = max(k - 1, 1)
    return T, G


def enum_fp(A, R, y=None):
    """Exact Fincke-Pohst: all integer z with (z+y)^T A (z+y) <= R  (A rational positive definite Gram).
    No floats: at each level the admissible z_i form an integer interval around the nearest integer to -c;
    we walk outwards from it while the exact rational test holds (convexity => complete)."""
    n = len(A)
    mu, Bn = gso(A)
    assert all(b > 0 for b in Bn)
    if y is None:
        y = [F(0)] * n
    out = []
    z = [0] * n
    nodes = [0]

    def rec(i, rem):
        # c_i = y_i + sum_{j>i} mu[j][i] (z_j + y_j)
        c = y[i] + sum((mu[j][i] * (z[j] + y[j]) for j in range(i + 1, n)), F(0))
        z0 = nearest_int(-c)
        for direction in (0, 1):
            zi = z0 if direction == 0 else z0 - 1
            while True:
                t = zi + c
                val = Bn[i] * t * t
                if val > rem:
                    break
                nodes[0] += 1
                z[i] = zi
                if i == 0:
                    out.append(list(z))
                else:
                    rec(i - 1, rem - val)
                zi = zi + 1 if direction == 0 else zi - 1
        z[i] = 0

    rec(n - 1, F(R))
    return out, nodes[0]


def canon(v):
    """sign representative: first nonzero entry positive"""
    for x in v:
        if x:
            return tuple(v) if x > 0 else tuple(-a for a in v)
    return tuple(v)


def vecmat(z, S):
    """z^T S (row combination)"""
    m = len(S[0])
    return [sum(z[i] * S[i][j] for i in range(len(z))) for j in range(m)]
