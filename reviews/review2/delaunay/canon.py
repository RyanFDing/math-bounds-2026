#!/usr/bin/env python3
"""Read a vertex file ('D c1..cn' meaning c/D, optionally .xz), write reduced form (D>0, gcd 1) to stdout. Usage: canon.py FILE"""
import sys, lzma
from math import gcd
f = lzma.open(sys.argv[1], "rt") if sys.argv[1].endswith(".xz") else open(sys.argv[1])
w = sys.stdout.write
for line in f:
    if line.startswith("#") or not line.strip(): continue
    a = [int(x) for x in line.split()]
    if not a: continue
    if a[0] < 0: a = [-x for x in a]
    assert a[0] > 0
    g = 0
    for x in a: g = gcd(g, x)
    w(" ".join(str(x // g) for x in a) + "\n")
