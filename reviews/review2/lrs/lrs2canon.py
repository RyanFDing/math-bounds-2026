#!/usr/bin/env python3
"""lrs V-representation (lines ' 1 p/q ...') -> 'D c1..cn' (D>0, gcd 1) on stdout; asserts every row is a vertex (leading 1)."""
import sys
from fractions import Fraction as F
from math import gcd, lcm
inside = False; nv = 0
for line in open(sys.argv[1]):
    if line.startswith("begin"): inside = True; continue
    if line.startswith("end"): break
    if not inside or line.startswith("*"): continue
    a = line.split()
    assert a[0] == "1", line   # 0 would be a ray
    x = [F(t) for t in a[1:]]
    D = 1
    for v in x: D = lcm(D, v.denominator)
    c = [int(v * D) for v in x]; g = D
    for v in c: g = gcd(g, v)
    sys.stdout.write(" ".join(map(str, [D // g] + [v // g for v in c])) + "\n"); nv += 1
sys.stderr.write(f"{nv} vertices\n")
