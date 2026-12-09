"""Numeric R(L9)^2 (lower estimate by ascent) for the 21609 construction at offset denominator q; strip margin."""
import sys, numpy as np, json
from fractions import Fraction as F
import lat, build
q = int(sys.argv[1])
L = build.construct("21609", q)
B9 = L["basis_float"][:9, :9]
C, nr = lat.enumerate_short(B9, 7.0)
rel = lat.voronoi_relevant(C, nr)
H = C[rel] @ B9; hn = nr[rel]
r2, x, vals = lat.covering_radius_ascent(H, hn, n_starts=int(sys.argv[2]) if len(sys.argv) > 2 else 300)
s2 = float(L["a"])**2
print(f"q={q} relevant={rel.sum()} R9^2>={r2:.6f}  strip diam^2 = {4*(r2+s2/12):.6f}  (need < 7)  margin {7-4*(r2+s2/12):+.5f}")
