"""Common exact + float helpers for the K12 cross-check (review4/cross). Written independently."""
import json, math, os
from fractions import Fraction as F
import numpy as np

ROOT = '/home/user/idea-loop'
HOLES = os.path.join(ROOT, 'r12/records/chi14/k12_holes.json')

def load_gram():
    d = json.load(open(HOLES))
    G = [[int(F(x)) for x in row] for row in d['gram']]
    assert all(F(x).denominator == 1 for row in d['gram'] for x in row)
    return G, d

def det_frac(M):
    M = [[F(x) for x in r] for r in M]; n = len(M); det = F(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None: return F(0)
        if p != i: M[i], M[p] = M[p], M[i]; det = -det
        det *= M[i][i]
        for r in range(i+1, n):
            f = M[r][i] / M[i][i]
            if f:
                for c in range(i, n): M[r][c] -= f * M[i][c]
    return det

def inv_frac(M):
    n = len(M); A = [[F(x) for x in r] + [F(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for i in range(n):
        p = next(r for r in range(i, n) if A[r][i] != 0); A[i], A[p] = A[p], A[i]
        piv = A[i][i]; A[i] = [x / piv for x in A[i]]
        for r in range(n):
            if r != i and A[r][i] != 0:
                f = A[r][i]; A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    return [r[n:] for r in A]

def rank_frac(rows):
    M = [[F(x) for x in r] for r in rows]; rk = 0
    if not M: return 0
    ncol = len(M[0])
    for c in range(ncol):
        p = next((r for r in range(rk, len(M)) if M[r][c] != 0), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]
        for r in range(rk+1, len(M)):
            if M[r][c] != 0:
                f = M[r][c] / M[rk][c]; M[r] = [a - f*b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk

def solve_frac(A, b):
    """least-squares-free exact solve of a consistent system A x = b with full column rank (A m x n, m>=n)."""
    m = len(A); n = len(A[0])
    M = [[F(x) for x in A[i]] + [F(b[i])] for i in range(m)]
    rk = 0; piv = []
    for c in range(n):
        p = next((r for r in range(rk, m) if M[r][c] != 0), None)
        if p is None: raise ValueError('rank deficient')
        M[rk], M[p] = M[p], M[rk]
        pv = M[rk][c]; M[rk] = [x / pv for x in M[rk]]
        for r in range(m):
            if r != rk and M[r][c] != 0:
                f = M[r][c]; M[r] = [a - f*bb for a, bb in zip(M[r], M[rk])]
        piv.append(c); rk += 1
    for r in range(rk, m):
        if M[r][n] != 0: raise ValueError('inconsistent')
    return [M[i][n] for i in range(n)]

def qf(G, v):
    """exact quadratic form v^T G v (v entries Fraction/int)."""
    n = len(v); s = 0
    for i in range(n):
        if v[i]:
            t = 0
            for j in range(n): t += G[i][j] * v[j]
            s += v[i] * t
    return s

def ldl(G):
    """exact G = sum_i d_i (x_i + sum_{j>i} mu[j][i] x_j)^2  (upper-triangular style for Fincke-Pohst, last coordinate first)."""
    n = len(G); A = [[F(x) for x in r] for r in G]
    d = [F(0)] * n; mu = [[F(0)] * n for _ in range(n)]
    # Q(x) = sum_i d_i (x_i + sum_{j>i} mu[i][j] x_j)^2 ; eliminate i = 0,1,...
    for i in range(n):
        d[i] = A[i][i]
        for j in range(i+1, n): mu[i][j] = A[i][j] / d[i]
        for j in range(i+1, n):
            for k in range(i+1, n):
                A[j][k] -= d[i] * mu[i][j] * mu[i][k]
    return d, mu

class Enum:
    """Fincke-Pohst enumeration of lattice points u in Z^n with Q(u - z) <= R. Exact mode uses Fractions at every
    node (pruning is exact); ranges come from float sqrt widened by +-1 and are filtered exactly, so it is exhaustive."""
    def __init__(self, G):
        self.G = G; self.n = len(G)
        self.d, self.mu = ldl(G)
        self.df = [float(x) for x in self.d]; self.muf = [[float(x) for x in r] for r in self.mu]
        self.Gf = np.array(G, dtype=float)
    def exact(self, z, R, strict=False):
        """all integer u with Q(u-z) <= R (or < R if strict). z: list of Fractions, R Fraction. Returns list of (u, Q)."""
        n = self.n; d = self.d; mu = self.mu; out = []
        u = [0] * n; w = [F(0)] * n
        def rec(i, rem):
            # centre for coordinate i
            c = z[i] - sum((mu[i][j] * w[j] for j in range(i+1, n)), F(0))
            # (u_i - c)^2 d_i <= rem
            if rem < 0: return
            h = math.sqrt(float(rem / d[i])) if rem > 0 else 0.0
            cf = float(c)
            lo = math.floor(cf - h) - 1; hi = math.ceil(cf + h) + 1
            for ui in range(lo, hi + 1):
                t = ui - c; val = d[i] * t * t
                if val > rem: continue
                u[i] = ui; w[i] = ui - z[i]
                r2 = rem - val
                if i == 0:
                    q = R - r2
                    if (q < R) if strict else True: out.append((list(u), q))
                else:
                    rec(i - 1, r2)
            w[i] = F(0)
        rec(n - 1, F(R))
        return out
    def flt(self, z, R):
        """float enumeration (search only): all u with Q(u-z) <= R (approx)."""
        n = self.n; d = self.df; mu = self.muf; out = []
        u = [0] * n; w = [0.0] * n
        def rec(i, rem):
            c = z[i] - sum(mu[i][j] * w[j] for j in range(i+1, n))
            h = math.sqrt(max(rem, 0.0) / d[i])
            for ui in range(math.ceil(c - h - 1e-12), math.floor(c + h + 1e-12) + 1):
                t = ui - c; r2 = rem - d[i] * t * t
                if r2 < -1e-9: continue
                u[i] = ui; w[i] = ui - z[i]
                if i == 0: out.append(list(u))
                else: rec(i - 1, r2)
            w[i] = 0.0
        rec(n - 1, R)
        return out
