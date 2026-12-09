#!/usr/bin/env python3
"""From deltile.py classes.pkl, write every vertex of Vor(0) (= c - s, s a point of a Delaunay cell with centre c, over all
cell classes mod L, i.e. all group images of the stored orbit representatives) as 'D c1 .. cn' (D > 0, gcd = 1), unsorted.
Also reports the exact max |x|^2 and how many vertices attain it. Usage: gen_vertices.py classes.pkl lattice.json OUT.txt"""
import sys, pickle, json
from fractions import Fraction as Fr
from math import gcd, lcm
d = pickle.load(open(sys.argv[1], "rb"))
lat = json.load(open(sys.argv[2])); n = lat["n"]
G = [[Fr(x) for x in r] for r in lat["gram"]]
grp = d["grp"]; classes = d["classes"]
def apply(g, x): return [sum(g[i][j] * x[j] for j in range(n)) for i in range(n)]
def fk(c): return tuple(x - (x.numerator // x.denominator) for x in c)
out = open(sys.argv[3], "w")
cnt = 0; mx = Fr(0); nmx = 0
for key, (c, pts, r2, osz, vol) in classes.items():
    seen = set()
    for g in grp:
        gc = apply(g, c); k = fk(gc)
        if k in seen: continue
        seen.add(k)
        for s in pts:
            gs = apply(g, list(s))
            x = [gc[i] - gs[i] for i in range(n)]
            D = 1
            for v in x: D = lcm(D, v.denominator)
            ci = [int(v * D) for v in x]
            gg = D
            for v in ci: gg = gcd(gg, v)
            out.write(" ".join(map(str, [D // gg] + [v // gg for v in ci])) + "\n")
            cnt += 1
        if r2 > mx: mx = r2; nmx = 0
        if r2 == mx: nmx += len(pts)
    assert len(seen) == osz, (len(seen), osz)
out.close()
print(json.dumps({"vertices_written": cnt, "max_norm": str(mx), "vertices_at_max": nmx}))
