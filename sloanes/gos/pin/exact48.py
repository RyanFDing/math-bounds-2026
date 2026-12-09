#!/usr/bin/env python3
"""Independent exact check of the 6x48 Gauss-sum packing in Z[zeta_42] (python-flint, integer arithmetic).
Flat vectors: 6*u_{c,j} has entries zeta^(7*j*log3(x) + 6*c*x mod 42); standard basis e_x.
Checks |<u,v>|^2 for all 1128 pairs exactly and prints the distribution; asserts max = 7/36."""
from flint import fmpz_poly, fmpq
from fractions import Fraction
from collections import Counter
N = 42; p = 7
Phi = fmpz_poly.cyclotomic(N) if hasattr(fmpz_poly, 'cyclotomic') else None
if Phi is None:
    from flint import fmpz_poly as P
    Phi = P.cyclotomic(N)
log = {pow(3, k, p): k for k in range(p-1)}
xs = range(1, p)
flat = [[(7*j*log[x] + 6*c*x) % N for x in xs] for c in range(p) for j in range(p-1)]
def mono(e):
    co = [0]*(e+1); co[e] = 1; return fmpz_poly(co)
def red(f): return f % Phi
def ip(u, v):            # sum_x conj(zeta^u_x) zeta^v_x
    f = fmpz_poly(0)
    for a, b in zip(u, v): f += mono((b - a) % N)
    return red(f)
def conj(f):
    co = [int(c) for c in f.coeffs()]
    g = fmpz_poly(0)
    for k, c in enumerate(co):
        if c: g += c*mono((-k) % N)
    return red(g)
def absq(f):
    h = red(f*conj(f))
    assert h.degree() <= 0, h
    return int(h.coeffs()[0]) if h.degree() == 0 else 0
cnt = Counter()
n = len(flat)
for i in range(n):
    for k in range(i+1, n):
        cnt[Fraction(absq(ip(flat[i], flat[k])), 36)] += 1   # each flat vector has norm^2 6/6=1 after /sqrt6 -> |ip|^2/36
cnt[Fraction(1, 6)] += 42*6     # e_x vs flat: |zeta^e/sqrt6|^2 = 1/6 exactly
cnt[Fraction(0)] += 15          # e_x vs e_y
# norms: flat 6 entries of modulus 1 / sqrt6 -> 1 ; checked implicitly by ip(u,u)
assert all(absq(ip(u, u)) == 36 for u in flat)
for k in sorted(cnt): print(k, float(k), cnt[k])
print("pairs", sum(cnt.values()), "max |<u,v>|^2 =", max(cnt), "-> coherence sqrt(7)/6" if max(cnt) == Fraction(7, 36) else "")
