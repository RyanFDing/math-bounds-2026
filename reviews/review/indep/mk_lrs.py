# Build an lrs H-representation of P = {c : 2 c^T G9 h <= h^T G9 h, h in H} (lattice coordinates) from the
# producers' facet list (data only; no producer code used).  Row format for lrs: b + A c >= 0 with
# b = D*h^T G h, A = -2 D (G h)^T, D = common denominator of G.
import json, sys
from fractions import Fraction as F
from math import lcm
d = json.load(open(sys.argv[1]))
G = [[F(x) for x in r] for r in d['gram']]
n = len(G)
H = d['facet_vectors']
D = 1
for r in G:
    for x in r: D = lcm(D, x.denominator)
out = open(sys.argv[2], 'w')
out.write('L9P\nH-representation\nbegin\n%d %d integer\n' % (len(H), n + 1))
for h in H:
    Gh = [sum(G[i][j] * h[j] for j in range(n)) for i in range(n)]
    hh = sum(h[i] * Gh[i] for i in range(n))
    row = [hh * D] + [-2 * D * g for g in Gh]
    assert all(x.denominator == 1 for x in row)
    out.write(' '.join(str(int(x)) for x in row) + '\n')
out.write('end\n')
print('D =', D, 'rows', len(H), 'distinct', len(set(map(tuple, H))), 'symmetric under -I:', set(map(tuple,H)) == set(tuple(-x for x in h) for h in H))
