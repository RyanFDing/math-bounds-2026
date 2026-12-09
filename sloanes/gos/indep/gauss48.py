#!/usr/bin/env python3
"""Exact verification of the 6x48 construction in Z[zeta_42] (no floating point).

Elements of Z[zeta_42] are integer polynomials reduced mod Phi_42(x) (degree 12),
which is an exact model of the ring.  w = zeta_7 = z^6, zeta_6 = z^7.
Vectors are scaled by sqrt(6): Fourier vectors U_{c,j}(x) = zeta_6^{j k(x)} w^{c x}
(k(x) = discrete log base 3), basis vectors scaled to sqrt(6) e_x.
Then 36 * |<u,v>|^2 = |<U,V>|^2 computed exactly; it must be a rational integer.
Squared overlap = |<U,V>|^2 / 36.
"""
import sys
from fractions import Fraction
from collections import Counter
import sympy

N = 42
x = sympy.symbols('x')
PHI = [int(c) for c in reversed(sympy.Poly(sympy.cyclotomic_poly(N, x), x).all_coeffs())]  # low->high
DEG = len(PHI) - 1
assert PHI[-1] == 1 and DEG == 12

def reduce(p):
    p = list(p)
    for k in range(len(p) - 1, DEG - 1, -1):
        c = p[k]
        if c:
            for t in range(DEG + 1):
                p[k - DEG + t] -= c * PHI[t]
    p = p[:DEG] + [0] * max(0, DEG - len(p))
    return tuple(p)

def zpow(e):
    e %= N
    p = [0] * (e + 1); p[e] = 1
    return reduce(p)

def add(a, b): return tuple(s + t for s, t in zip(a, b))
def mul(a, b):
    p = [0] * (2 * DEG)
    for i, s in enumerate(a):
        if s:
            for j, t in enumerate(b):
                if t: p[i + j] += s * t
    return reduce(p)
def conj(a):
    r = [0] * DEG
    acc = tuple([0] * DEG)
    for i, s in enumerate(a):
        if s: acc = add(acc, tuple(s * c for c in zpow(-i)))
    return acc
ZERO = tuple([0] * DEG)

# discrete log base 3 in F7*
dlog = {}
g = 1
for k in range(6):
    dlog[g] = k; g = (g * 3) % 7
assert sorted(dlog) == [1, 2, 3, 4, 5, 6]
X = [1, 2, 3, 4, 5, 6]  # coordinate order

# vectors as lists of exponents of zeta_42 (Fourier) or None/'basis'
vecs = []
labels = []
for c in range(7):
    for j in range(6):
        # zeta_6^{j k} w^{c x} = z^{7 j k + 6 c x}
        vecs.append([zpow(7 * j * dlog[xx] + 6 * c * xx) for xx in X]); labels.append(('F', c, j))
SQ6 = None  # basis vectors scaled by sqrt(6): handle pair values analytically below
for t in range(6):
    labels.append(('E', t))

def ip(u, v):
    s = ZERO
    for a, b in zip(u, v): s = add(s, mul(conj(a), b))
    return s

vals = Counter()
maxv = Fraction(0)
n = len(labels)
for i in range(n):
    for j in range(i + 1, n):
        li, lj = labels[i], labels[j]
        if li[0] == 'F' and lj[0] == 'F':
            s = ip(vecs[i], vecs[j])
            m = mul(s, conj(s))
            assert all(c == 0 for c in m[1:]), (li, lj, m)  # rational integer
            v = Fraction(m[0], 36)
        elif li[0] == 'F' and lj[0] == 'E':
            # <u_F, e_t> = conj(u_F(x_t)); |.|^2 = |root of unity|^2 / 6 = 1/6 exactly
            m = mul(vecs[i][lj[1]], conj(vecs[i][lj[1]]))
            assert m == zpow(0)
            v = Fraction(1, 6)
        else:
            v = Fraction(0)  # distinct standard basis vectors
        vals[v] += 1
        maxv = max(maxv, v)
# norms: each Fourier vector has |U|^2 = sum |root|^2 = 6 -> unit after /sqrt6
for u in vecs:
    m = ip(u, u); assert m == tuple([6] + [0] * (DEG - 1))
print("pairs", sum(vals.values()))
for v in sorted(vals): print(f"  |<u,v>|^2 = {v}  count {vals[v]}")
print("max |<u,v>|^2 =", maxv, " => coherence = sqrt(7)/6 exactly" if maxv == Fraction(7, 36) else "")
ok = dict(vals) == {Fraction(0): 120, Fraction(1, 36): 126, Fraction(1, 6): 252, Fraction(7, 36): 630} and maxv == Fraction(7, 36)
print("CLAIM", "VERIFIED" if ok else "FAILED")

# ---- compare with the file (high precision, up to order of vectors) ----
if len(sys.argv) > 1:
    import mpmath
    mpmath.mp.dps = 60
    toks = open(sys.argv[1]).read().split()
    d, nn = 6, 48
    assert len(toks) == 2 * d * nn
    re_, im_ = toks[:d * nn], toks[d * nn:]
    F = []
    for i in range(nn):
        v = [mpmath.mpc(mpmath.mpf(re_[i * d + k]), mpmath.mpf(im_[i * d + k])) for k in range(d)]
        nr = mpmath.sqrt(sum(abs(z) ** 2 for z in v))
        F.append([z / nr for z in v])
    w = mpmath.exp(2j * mpmath.pi / 7)
    T = []
    for c in range(7):
        for j in range(6):
            T.append([mpmath.exp(2j * mpmath.pi * j * dlog[xx] / 6) * w ** (c * xx) / mpmath.sqrt(6) for xx in X])
    for t in range(6):
        T.append([mpmath.mpc(1 if k == t else 0) for k in range(6)])
    used = set(); worst = mpmath.mpf(0); worst_phase = mpmath.mpf(0)
    for i, u in enumerate(F):
        best = None
        for k, t in enumerate(T):
            if k in used: continue
            dist = max(abs(a - b) for a, b in zip(u, t))
            if best is None or dist < best[0]: best = (dist, k)
        used.add(best[1]); worst = max(worst, best[0])
    print("file vs formula (exact entries, matched up to vector order): max |entry diff| =",
          mpmath.nstr(worst, 5), " bijection:", len(used) == 48)
    print("FILE", "AGREES (<1e-30)" if worst < mpmath.mpf('1e-30') and len(used) == 48 else "DISAGREES")
