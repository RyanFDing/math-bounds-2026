#!/usr/bin/env python3
"""Exact 6x48 packing: coordinates indexed by x in F7* = {1..6}.
  u_{c,j}(x) = chi_j(x) * w^(c*x) / sqrt6,  c in Z7, j in Z6, chi_j(3^k) = e^(2 pi i j k/6)  (3 generates F7*), w = e^(2 pi i/7)
  plus the 6 standard basis vectors e_x.  42 + 6 = 48 lines, coherence sqrt(7)/6 (Gauss sums).
Writes the board file format (real parts then imaginary parts, 40 digits)."""
import sys
from mpmath import mp, mpf, exp, pi, sqrt, mpc
mp.dps = 50
p, g = 7, 3
log = {pow(g, k, p): k for k in range(p-1)}
xs = list(range(1, p))
vecs = []
for c in range(p):
    for j in range(p-1):
        vecs.append([exp(2j*pi*(mpf(j*log[x])/(p-1) + mpf(c*x % p)/p))/sqrt(p-1) for x in xs])
for x in xs:
    vecs.append([mpc(1 if y == x else 0) for y in xs])
out = sys.argv[1] if len(sys.argv) > 1 else "6x48_gauss.txt"
with open(out, "w") as f:
    for v in vecs:
        for z in v: f.write(mp.nstr(z.real, 40, min_fixed=-1, max_fixed=1) + "\n")
    for v in vecs:
        for z in v: f.write(mp.nstr(z.imag, 40, min_fixed=-1, max_fixed=1) + "\n")
print("wrote", out, len(vecs))
