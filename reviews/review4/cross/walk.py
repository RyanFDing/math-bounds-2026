"""Independent Delaunay-cell location for K12 (review4/cross).
For a point x (lattice coordinates), the Delaunay cell containing x is found by the simplex method on
   min sum_p lam_p |p|^2  s.t.  sum_p lam_p (p,1) = (x,1), lam >= 0   (p over all of K12, column generation)
whose dual is  max r^2 - |x - z|^2 over empty spheres (z, r).  Pricing a column p = |p - z|^2 - r^2 (z, r = circumsphere
of the current basis simplex), so the entering column is the closest lattice point to z (a CVP), and the method stops
when no lattice point is strictly inside the circumsphere. Floats only; every result is confirmed exactly elsewhere."""
import sys, math, random
import numpy as np
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from common import load_gram, ldl
from fractions import Fraction as F

G_int, _ = load_gram()
G = np.array(G_int, dtype=float)
n = 12
_d, _mu = ldl(G_int)
D = [float(x) for x in _d]
MU = [[float(x) for x in r] for r in _mu]

def cvp(z, R0=None):
    """closest lattice point to z (float, Schnorr-Euchner with shrinking radius). returns (u, d2)."""
    z = [float(t) for t in z]
    # Babai start for radius
    best = [None, R0 if R0 is not None else float('inf')]
    u = [0]*n; w = [0.0]*n
    def rec(i, part):
        c = z[i] - sum(MU[i][j]*w[j] for j in range(i+1, n))
        r = round(c); step = 0
        # zig-zag around c
        cand = [r]
        # generate in order of |ui - c|
        k = 1
        while True:
            for ui in ((r + k, r - k) if c >= r else (r - k, r + k)) if k > 0 else ():
                pass
            break
        order = []
        h = math.sqrt(max(best[1] - part, 0.0) / D[i]) if best[1] < float('inf') else 3.0
        lo = math.ceil(c - h - 1e-12); hi = math.floor(c + h + 1e-12)
        if best[1] == float('inf'):
            lo, hi = r, r
        order = sorted(range(lo, hi + 1), key=lambda t: abs(t - c))
        for ui in order:
            t = ui - c; val = part + D[i]*t*t
            if val >= best[1]: break
            u[i] = ui; w[i] = ui - z[i]
            if i == 0:
                best[0] = list(u); best[1] = val
            else:
                rec(i - 1, val)
        w[i] = 0.0
    rec(n - 1, 0.0)        # Babai (radius inf -> only rounding)
    rec(n - 1, 0.0)        # full search with radius = Babai distance (strictly smaller points only)
    return best[0], best[1]

def circum(P):
    P = np.array(P, dtype=float)
    A = 2*(P[1:] - P[0]) @ G
    nn = np.einsum('ij,jk,ik->i', P, G, P)
    b = nn[1:] - nn[0]
    z = np.linalg.solve(A, b)
    v = P[0] - z
    return z, float(v @ G @ v)

def kuhn(x):
    u = np.floor(x).astype(int); f = x - u
    order = np.argsort(-f)
    pts = [u.copy()]; cur = u.copy()
    for i in order:
        cur = cur.copy(); cur[i] += 1; pts.append(cur)
    return pts

def locate(x, maxit=10000):
    """returns basis (13 integer points) of a Delaunay simplex containing x (in the Delaunay subdivision refined)."""
    basis = kuhn(x)
    xa = np.append(x, 1.0)
    for it in range(maxit):
        M = np.array([np.append(p, 1.0) for p in basis]).T
        lam = np.linalg.solve(M, xa)
        z, r2 = circum(basis)
        q, d2 = cvp(z, R0=r2)
        if q is None or d2 >= r2 - 1e-9:
            return basis, z, r2, it
        dq = np.linalg.solve(M, np.append(np.array(q, dtype=float), 1.0))
        ratios = [(lam[i]/dq[i], i) for i in range(13) if dq[i] > 1e-12]
        _, i = min(ratios)
        basis[i] = np.array(q, dtype=int)
    raise RuntimeError('no convergence')

def exact_circum(basis):
    P = [[int(t) for t in p] for p in basis]
    A = [[2*sum((P[i][a]-P[0][a])*G_int[a][b] for a in range(n)) for b in range(n)] for i in range(1, 13)]
    def nrm(p): return sum(p[a]*G_int[a][b]*p[b] for a in range(n) for b in range(n))
    bb = [nrm(P[i]) - nrm(P[0]) for i in range(1, 13)]
    from common import solve_frac
    z = solve_frac(A, bb)
    v = [P[0][a] - z[a] for a in range(n)]
    r2 = sum(v[a]*G_int[a][b]*v[b] for a in range(n) for b in range(n))
    return z, r2

def key_of(z):
    """class of an exact rational point mod K12: fractional parts as (num, den) strings."""
    return tuple(t - math.floor(t) for t in z)
