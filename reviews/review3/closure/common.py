# review3: shared exact data for the checks of the L10_28812 vertex list (own code).
import json, sys, os
from math import lcm, gcd
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'lrs')); from mkine import load, rows_for_P
ROOT = os.path.join(os.path.dirname(__file__), '..', '..')
d, G = load(os.path.join(ROOT, 'prestige-geo/chrom/covrad/outL10_28812/L10_28812.covrad.json'))
H = [list(map(int, h)) for h in d['facet_vectors']]; n = 10
Pint = []
for r in rows_for_P(G, H):
    den = lcm(*[x.denominator for x in r]); Pint.append([int(x*den) for x in r])
# row r:  B[r]*D + A[r].C >= 0  for the point C/D
A = np.array([r[1:] for r in Pint], dtype=np.int64); B = np.array([r[0] for r in Pint], dtype=np.int64)
AL = [list(map(int, r[1:])) for r in Pint]; BL = [int(r[0]) for r in Pint]
W = np.array(json.load(open(os.path.join(ROOT, 'prestige-geo/chrom/W_isometry.json')))['W'], dtype=np.int64)
Gden = lcm(*[x.denominator for r in G for x in r]); GI = [[int(x*Gden) for x in r] for r in G]
PRIMES = [2147483647, 2147483629, 2147483587]
def key(row): return np.asarray(row, dtype=np.int64).tobytes()
def normalize(Dv, C):
    if Dv < 0: Dv = -Dv; C = [-x for x in C]
    g = Dv
    for x in C: g = gcd(g, x)
    return [Dv//g] + [x//g for x in C]
