#!/usr/bin/env python3
"""Cross-check of the S6 enumeration with a different method: float Fincke-Pohst (numpy Cholesky, no lattice
reduction, enlarged bound cutoff*(1+1e-6)+1e-6) on the basis `sub` of G, then exact filtering v.v < cutoff.
Prints the number of +-pairs.  usage: python3 float_count.py lattice.json dcert.json"""
import sys, json, math
from fractions import Fraction as F
import numpy as np

lat, dc = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
G = [[F(str(x)) for x in r] for r in lat["gram"]]
S = [[int(x) for x in r] for r in lat["sub"]]
n = len(G)
cut = F(str(dc["cutoff"]))
B = np.array([[float(sum(S[i][k] * G[k][l] * S[j][l] for k in range(n) for l in range(n))) for j in range(n)]
              for i in range(n)])
Lc = np.linalg.cholesky(B)            # B = Lc Lc^T ;  x^T B x = |Lc^T x|^2
Rt = Lc.T                             # upper triangular
bound = float(cut) * (1 + 1e-6) + 1e-6
out = []
x = [0] * n


def rec(i, rem):
    # coordinate i, with x[i+1..] fixed: contribution (Rt[i,i] x_i + sum_{j>i} Rt[i,j] x_j)^2
    s = sum(Rt[i, j] * x[j] for j in range(i + 1, n))
    c = -s / Rt[i, i]
    rad = math.sqrt(max(rem, 0)) / Rt[i, i]
    for xi in range(math.ceil(c - rad), math.floor(c + rad) + 1):
        x[i] = xi
        t = (Rt[i, i] * xi + s) ** 2
        if t <= rem:
            if i == 0:
                if any(x):
                    out.append(list(x))
            else:
                rec(i - 1, rem - t)
    x[i] = 0


rec(n - 1, bound)
pairs = set()
for a in out:
    v = [sum(a[i] * S[i][j] for i in range(n)) for j in range(n)]
    if sum(G[i][j] * v[i] * v[j] for i in range(n) for j in range(n)) < cut:
        pairs.add(max(tuple(v), tuple(-y for y in v)))
print(f"float Fincke-Pohst on sub basis: {len(out)} candidates, {len(pairs)} +-pairs with exact v.v < {cut}")
