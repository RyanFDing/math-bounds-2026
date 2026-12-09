# build lrs H-representation of P = {c : 2 c^T G h <= h^T G h, h in H} (lattice coords), integer rows: b + a.x >= 0
import sys, json
from fractions import Fraction as F
from math import lcm
d = json.load(open(sys.argv[1])); n = d["n"]
G = [[F(x) for x in r] for r in d["gram"]]; H = d["facet_vectors"]
den = 1
for r in G:
    for x in r: den = lcm(den, x.denominator)
Gi = [[int(x*den) for x in r] for r in G]
rows = []
for h in H:
    Gh = [sum(Gi[i][j]*h[j] for j in range(n)) for i in range(n)]
    hh = sum(h[i]*Gh[i] for i in range(n))
    rows.append([hh] + [-2*g for g in Gh])
assert len(set(map(tuple, rows))) == len(rows)
with open(sys.argv[2], "w") as f:
    f.write("L10P\nH-representation\nbegin\n%d %d integer\n" % (len(rows), n+1))
    for r in rows: f.write(" ".join(map(str, r)) + "\n")
    f.write("end\n")
print(len(rows), "rows, den", den)
