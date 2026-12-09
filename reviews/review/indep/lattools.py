"""Own lattice tools (independent of producers' code): exact Gram handling, float Fincke-Pohst enumeration via
fpenum.so (own C code), exact rational re-verification."""
import ctypes, json, os
import numpy as np
from fractions import Fraction as F

_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fpenum.so'))
_lib.fp_enum.restype = ctypes.c_int
_lib.fp_enum.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_double,
                         ctypes.c_int, ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)]

def load_gram(path, n=None):
    d = json.load(open(path))
    G = [[F(x) for x in r] for r in d['gram']]
    if n is not None:
        G = [r[:n] for r in G[:n]]
    return G

def ldl_exact(G):
    """G = U^T diag(D) U, U unit upper triangular (exact). Returns (D, U)."""
    n = len(G)
    A = [r[:] for r in G]
    D = [F(0)] * n
    U = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        D[i] = A[i][i]
        assert D[i] > 0
        for j in range(i + 1, n):
            U[i][j] = A[i][j] / D[i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                A[j][k] -= D[i] * U[i][j] * U[i][k]
    return D, U

class Lattice:
    def __init__(self, G):
        self.G = G
        self.n = len(G)
        self.Gf = np.array([[float(x) for x in r] for r in G])
        D, U = ldl_exact(G)
        q = np.zeros((self.n, self.n))
        for i in range(self.n):
            q[i, i] = float(D[i])
            for j in range(i + 1, self.n):
                q[i, j] = float(U[i][j])
        self.q = np.ascontiguousarray(q.ravel())
        self.det = 1
        for x in D: self.det *= x

    def enum(self, t, r2, maxout=200000):
        """All integer c with (c-t)G(c-t) <= r2 (float, with tiny safety margin). Returns (C int array, dist float array)."""
        n = self.n
        t = np.ascontiguousarray(np.asarray(t, dtype=float))
        r2m = float(r2) * (1 + 1e-12) + 1e-12
        out = np.zeros(maxout * n, dtype=np.int32)
        dist = np.zeros(maxout)
        k = _lib.fp_enum(n, self.q.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                         r2m, maxout, out.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), dist.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        if k > maxout:
            raise RuntimeError('enum overflow %d' % k)
        C = out[:k * n].reshape(k, n).astype(np.int64)
        # recompute distances directly in float (independent of the recursion)
        X = C - t
        d = np.einsum('ij,jk,ik->i', X, self.Gf, X)
        return C, d

    def babai_guess(self, t):
        return float(np.dot(np.ones(self.n), np.diag(self.Gf))) # crude upper bound on squared covering radius (sum of norms)

    def nearest(self, t, r0=None):
        """Float nearest-point distance^2 and points within window."""
        r2 = r0 if r0 is not None else 2.0
        while True:
            C, d = self.enum(t, r2)
            if len(d):
                return C, d
            r2 *= 2

    def exact_norm(self, x):
        n = self.n
        return sum(x[i] * self.G[i][j] * x[j] for i in range(n) for j in range(n))

    def exact_min_dist(self, y, extra=F(1, 10**6)):
        """y: list of Fractions (lattice coordinates). Exact min_{c in Z^n} (c-y)G(c-y), plus the list of minimisers.
        Completeness: enumeration radius = float(candidate)+1e-6 covers every point whose exact distance is <= candidate,
        since float error of the enumeration is < 1e-9 here."""
        yf = np.array([float(v) for v in y])
        C, d = self.nearest(yf, 0.5)
        cand = float(np.min(d))
        C, d = self.enum(yf, cand + float(extra))
        best = None; arg = []
        for c in C:
            x = [int(c[i]) - y[i] for i in range(self.n)]
            v = self.exact_norm(x)
            if best is None or v < best:
                best, arg = v, [tuple(int(z) for z in c)]
            elif v == best:
                arg.append(tuple(int(z) for z in c))
        assert best is not None and float(best) <= cand + 1e-9
        return best, arg

def solve_exact(A, b):
    """Solve square rational system A y = b exactly (Gaussian elimination with Fractions). Returns None if singular."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None: return None
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        M[col] = [v / p for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [a - f * c for a, c in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]
