"""Exact L11 / G11 from the 28812 base: b_11 = (sum c_i b_i, t), c_i = round(q * c_float_i)/q, t2 rational.
Usage: build11.py opt.json q t2 m out.json   (opt.json has "c" = float L10 coords)"""
import sys, json
from fractions import Fraction as F
base = json.load(open("../lattice_28812.json"))
G10 = [[F(x) for x in r] for r in base["gram"]]; S10 = base["sub"]
opt = json.load(open(sys.argv[1])); q = int(sys.argv[2]); t2 = F(sys.argv[3]); m = int(sys.argv[4])
c = [F(round(x * q), q) for x in opt["c"]]
g = [sum(G10[i][j] * c[j] for j in range(10)) for i in range(10)]
qq = sum(c[i] * g[i] for i in range(10)) + t2
G11 = [G10[i] + [g[i]] for i in range(10)] + [g + [qq]]
sub = [list(r) + [0] for r in S10] + [[0] * 10 + [m]]
out = dict(n=11, gram=[[str(x) for x in r] for r in G11], sub=sub, index=28812 * m, t2=str(t2), c_L10coords=[str(x) for x in c],
           notes=("L11 = L10 x {0} + Z (c, t), L10 = chrom/lattice_28812.json (rows 1-10), b_11 = (sum c_i b_i, t), t^2 = t2. "
                  f"G11 = G10 x {{0}} + Z {m} b_11. Offset c re-optimised numerically (d11/opt11b.py, seed: Ivanov-Glushkova's "
                  f"dim11 candidate), rounded to multiples of 1/{q} in L10 coordinates."))
json.dump(out, open(sys.argv[5], "w"), indent=1)
print("written", sys.argv[5], "index", out["index"])
