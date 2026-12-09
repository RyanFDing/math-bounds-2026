"""Own helpers (no code from the cloned repository is imported or executed).

Exact part: Q(omega) arithmetic with Fractions, Gram matrices.
Numeric part: LLL (python-flint on a scaled integer copy), Fincke-Pohst enumeration,
Voronoi-relevant test, distance to Voronoi cell by Lawson-Hanson LDP (scipy nnls),
covering radius from below by LP vertex ascent.
"""
from fractions import Fraction as F
import math
import numpy as np

# ---------------- exact Q(omega) ----------------
# element p + q*omega stored as (p, q), omega^2 = -1 - omega


def qmul(x, y):
    p, q = x
    r, s = y
    return (p * r - q * s, p * s + q * r - q * s)


def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qscale(c, x):
    return (c * x[0], c * x[1])


OM = (F(0), F(1))
ONE = (F(1), F(0))
ZERO = (F(0), F(0))
THETA = (F(1), F(2))        # omega - conj(omega) = 1 + 2 omega


def re_herm(x, y):
    """Re( conj(x) * y ) for x = p+q w, y = r+s w :  pr + qs - (ps+qr)/2."""
    p, q = x
    r, s = y
    return p * r + q * s - (p * s + q * r) / 2


def vdot(u, v):
    return sum(re_herm(a, b) for a, b in zip(u, v))


def vmul(c, u):
    return [qmul(c, a) for a in u]


def vadd(u, v):
    return [qadd(a, b) for a, b in zip(u, v)]


def vscale(c, u):
    return [qscale(c, a) for a in u]


def realify(u):
    out = []
    for p, q in u:
        out += [float(p) - float(q) / 2, float(q) * math.sqrt(3) / 2]
    return out


def e8_theta_vectors():
    """E8 (min norm 3) = theta-construction over the tetracode; Z-basis u1, w u1, ..., u4, w u4."""
    t = THETA
    rows = [
        [ONE, ONE, ONE, ZERO],
        [ZERO, ONE, (F(-1), F(0)), ONE],
        [t, ZERO, ZERO, ZERO],
        [ZERO, t, ZERO, ZERO],
    ]
    out = []
    for u in rows:
        out.append(u)
        out.append(vmul(OM, u))
    return out


def gram_exact(vecs):
    n = len(vecs)
    return [[vdot(vecs[i], vecs[j]) for j in range(n)] for i in range(n)]


def det_frac(M):
    M = [list(map(F, r)) for r in M]
    n = len(M)
    d = F(1)
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            return F(0)
        if p != i:
            M[i], M[p] = M[p], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            if f:
                for c in range(i, n):
                    M[r][c] -= f * M[i][c]
    return d


# ---------------- numeric ----------------

def lll_transform(B):
    """Return integer T (unimodular) such that T @ B is LLL reduced (B rows, float)."""
    import flint
    S = 2 ** 40
    M = flint.fmpz_mat([[int(round(x * S)) for x in row] for row in B.tolist()])
    L, T = M.lll(transform=True)
    T = np.array([[int(T[i, j]) for j in range(T.ncols())] for i in range(T.nrows())], dtype=np.int64)
    return T


def enumerate_short(B, bound_sq, eps=1e-9):
    """All integer x != 0 (both signs) with |x B|^2 <= bound_sq. Returns int coords (rows) wrt B
    and norms^2.  B rows = basis (float).  Fincke-Pohst after LLL."""
    B = np.asarray(B, float)
    n = B.shape[0]
    T = lll_transform(B)
    Br = T @ B
    G = Br @ Br.T
    R = np.linalg.cholesky(G).T          # G = R^T R, R upper triangular
    q = R / np.diag(R)[:, None]          # q[i,j] = R[i,j]/R[i,i]
    d = np.diag(R) ** 2
    bound = bound_sq + eps
    res = []
    x = np.zeros(n, dtype=np.int64)

    def rec(i, rem):
        # centre for coordinate i
        c = -float(q[i, i + 1:] @ x[i + 1:]) if i < n - 1 else 0.0
        r = math.sqrt(max(rem, 0.0) / d[i])
        lo = math.ceil(c - r)
        hi = math.floor(c + r)
        if i == 0:
            if hi >= lo:
                ks = np.arange(lo, hi + 1)
                for k in ks:
                    xx = x.copy()
                    xx[0] = k
                    res.append(xx)
            return
        for k in range(lo, hi + 1):
            x[i] = k
            rec(i - 1, rem - d[i] * (k - c) ** 2)
        x[i] = 0

    rec(n - 1, bound)
    X = np.array(res, dtype=np.int64)
    X = X[np.any(X != 0, axis=1)]
    C = X @ T                             # coords wrt original B
    V = C @ B
    nr = np.einsum('ij,ij->i', V, V)
    keep = nr <= bound
    o = np.argsort(nr[keep], kind='stable')
    return C[keep][o], nr[keep][o]


def voronoi_relevant(C, nr, tol=1e-7):
    """Given ALL lattice vectors with norm^2 <= bound (int coords C, norms nr), return mask of
    Voronoi-relevant ones: +-v are the only shortest vectors of the coset v + 2L.
    Exact for vectors in the list (a shorter coset member would also be in the list)."""
    key = {}
    for i, c in enumerate(C):
        k = tuple((c % 2).tolist())
        key.setdefault(k, []).append(i)
    mask = np.zeros(len(C), bool)
    for k, idx in key.items():
        if not any(k):
            continue
        m = min(nr[i] for i in idx)
        mins = [i for i in idx if nr[i] <= m + tol]
        if len(mins) == 2:
            mask[mins] = True
    return mask


def dist_to_cell(p, H, hn):
    """dist(p, {x : 2 x.h <= |h|^2 for rows h of H}); hn = |h|^2.  LDP via NNLS.
    Returns (dist, mu) with mu >= 0 dual multipliers (certificate: w = sum mu_h h)."""
    from scipy.optimize import nnls
    # y = x - p ; constraints  h.y <= hn/2 - h.p  =: dd   ->  (-h).y >= -dd
    dd = hn / 2 - H @ p
    if np.all(dd >= 0):
        return 0.0, None
    n = H.shape[1]
    E = np.vstack([-H.T, -dd[None, :]])
    f = np.zeros(n + 1)
    f[n] = 1.0
    u, _ = nnls(E, f, maxiter=20000)
    r = E @ u - f
    y = -r[:n] / r[n]
    return float(np.linalg.norm(y)), u


def covering_radius_ascent(H, hn, n_starts=200, seed=0, iters=40):
    """Lower estimate of R: local maxima of |x|^2 on V = {2 x.h <= |h|^2} by successive LPs."""
    from scipy.optimize import linprog
    rng = np.random.default_rng(seed)
    n = H.shape[1]
    best, bestx, vals = 0.0, None, []
    b = hn / 2
    for _ in range(n_starts):
        c = rng.normal(size=n)
        prev = -1.0
        x = None
        for _ in range(iters):
            r = linprog(-c, A_ub=H, b_ub=b, bounds=[(None, None)] * n, method='highs-ds')
            if not r.success:
                break
            x = r.x
            v = float(x @ x)
            if v <= prev + 1e-12:
                break
            prev = v
            c = x
        if x is not None:
            vals.append(prev)
            if prev > best:
                best, bestx = prev, x.copy()
    return best, bestx, vals
