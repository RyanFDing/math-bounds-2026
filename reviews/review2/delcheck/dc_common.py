"""delcheck: own exact helpers (no code from deltile.py; no flint/ppl/numpy in the decision paths).
- lattice loading, exact LDL (G = U^T diag(d) U, U unit upper triangular)
- exact enumeration of all integer y with q(y - c) <= R (Fincke-Pohst with exact interval expansion, no floats)
- Bareiss integer determinant, affine rank
- placing (beneath-beyond) triangulation volume, exact integers
"""
import json
from fractions import Fraction as Fr

def load_lattice(path):
    d = json.load(open(path))
    n = d["n"]
    G = [[Fr(x) for x in r] for r in d["gram"]]
    assert all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
    return n, G

def ldl(G):
    n = len(G)
    d = [None] * n
    U = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        d[i] = G[i][i] - sum(d[k] * U[k][i] ** 2 for k in range(i))
        assert d[i] > 0, "not positive definite"
        for j in range(i + 1, n):
            U[i][j] = (G[i][j] - sum(d[k] * U[k][i] * U[k][j] for k in range(i))) / d[i]
    return d, U

def qf(G, x):
    n = len(G)
    return sum(x[i] * G[i][j] * x[j] for i in range(n) for j in range(n))

def enum_ball(d, U, c, R):
    """all integer y (tuples) with q(y - c) <= R, exact. q(z) = sum_i d_i (z_i + sum_{j>i} U_ij z_j)^2.
    Returns list of (y, q(y-c))."""
    n = len(d)
    out = []
    z = [None] * n
    y = [0] * n
    def rec(i, P):
        s = sum((U[i][j] * z[j] for j in range(i + 1, n)), Fr(0))
        ctr = c[i] - s          # (Uz)_i = y_i - ctr
        rem = R - P
        f = ctr.numerator // ctr.denominator
        # downward from f, upward from f+1; feasible set in y_i is an interval containing ctr's neighbourhood
        for start, step in ((f, -1), (f + 1, 1)):
            yi = start
            while True:
                t = yi - ctr
                val = d[i] * t * t
                if val > rem: break
                y[i] = yi; z[i] = yi - c[i]
                if i == 0: out.append((tuple(y), P + val))
                else: rec(i - 1, P + val)
                yi += step
        y[i] = 0; z[i] = None
    rec(n - 1, Fr(0))
    return out

def det_bareiss(M):
    """exact integer determinant (fraction-free Gaussian elimination)."""
    A = [list(map(int, r)) for r in M]
    n = len(A)
    if n == 0: return 1
    sign = 1; prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]; sign = -sign; break
            else:
                return 0
        akk = A[k][k]
        for i in range(k + 1, n):
            aik = A[i][k]
            Ai = A[i]; Ak = A[k]
            for j in range(k + 1, n):
                Ai[j] = (Ai[j] * akk - aik * Ak[j]) // prev
        prev = akk
    return sign * A[n - 1][n - 1]

def rank_int(rows):
    """rank of an integer matrix (fraction-free elimination)."""
    A = [list(map(int, r)) for r in rows]
    if not A: return 0
    m = len(A[0]); r = 0
    for col in range(m):
        piv = None
        for i in range(r, len(A)):
            if A[i][col] != 0: piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        for i in range(r + 1, len(A)):
            if A[i][col] != 0:
                a, b = A[r][col], A[i][col]
                A[i] = [a * x - b * y for x, y in zip(A[i], A[r])]
        r += 1
        if r == len(A): break
    return r

def affrank(pts):
    p0 = pts[0]
    return rank_int([[a - b for a, b in zip(p, p0)] for p in pts[1:]])

def orient(face_pts, x):
    f0 = face_pts[0]
    rows = [[a - b for a, b in zip(p, f0)] for p in face_pts[1:]]
    rows.append([a - b for a, b in zip(x, f0)])
    return det_bareiss(rows)

def placing_volume(pts, order_seed=None):
    """n! * vol(conv(pts)) via a placing (beneath-beyond) triangulation; pts integer n-vectors, full-dimensional.
    Returns (normalised volume, number of simplices)."""
    import random
    P = [tuple(p) for p in pts]
    n = len(P[0])
    idx = list(range(len(P)))
    if order_seed is not None: random.Random(order_seed).shuffle(idx)
    # initial simplex: greedy affinely independent
    S = [idx[0]]
    for k in idx[1:]:
        if len(S) == n + 1: break
        if affrank([P[i] for i in S + [k]]) == len(S): S.append(k)
    assert len(S) == n + 1, "not full-dimensional"
    simplices = [tuple(S)]
    # boundary faces: frozenset(face indices) -> (face tuple, opposite vertex index, sign of orient(opp))
    bnd = {}
    def add_face(face, opp):
        fs = frozenset(face)
        if fs in bnd:
            del bnd[fs]
        else:
            o = orient([P[i] for i in face], P[opp]); assert o != 0
            bnd[fs] = (tuple(face), o > 0)
    for k in range(n + 1):
        add_face([S[j] for j in range(n + 1) if j != k], S[k])
    for p in idx:
        if p in S: continue
        vis = []
        for fs, (face, opp_pos) in bnd.items():
            o = orient([P[i] for i in face], P[p])
            if o != 0 and (o > 0) != opp_pos: vis.append(fs)
        assert vis, "point inside current hull (not in convex position?)"
        for fs in vis:
            face, _ = bnd.pop(fs)
            simplices.append(face + (p,))
        for fs in vis:
            face = list(fs)
            for q in face:
                sub = [i for i in face if i != q] + [p]
                add_face(sub, q)
    vol = 0
    for T in simplices:
        v0 = P[T[0]]
        vol += abs(det_bareiss([[a - b for a, b in zip(P[i], v0)] for i in T[1:]]))
    return vol, len(simplices)
