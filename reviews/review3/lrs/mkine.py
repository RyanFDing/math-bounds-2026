# review3: own lrs H-representation for P = {c : 2 c^T G h <= h^T G h, h in H} (lattice coordinates c),
# optionally intersected with a cone (sector) given by rational functionals.  Exact (fractions).
import json, sys
from fractions import Fraction as F
from math import lcm
def load(path):
    d = json.load(open(path)); G = [[F(x) for x in r] for r in d['gram']]
    return d, G
def mat_vec(G, h): return [sum(G[i][j]*h[j] for j in range(len(h))) for i in range(len(G))]
def rows_for_P(G, H):
    rows = []
    for h in H:
        Gh = mat_vec(G, h); hh = sum(a*b for a, b in zip(h, Gh))
        # lrs row [b, a]: b + a.x >= 0 ;  hh - 2 Gh.c >= 0
        rows.append([hh] + [-2*x for x in Gh])
    return rows
def write_ine(rows, n, out, extra=''):
    with open(out, 'w') as f:
        f.write('review3\nH-representation\nbegin\n%d %d rational\n' % (len(rows), n+1))
        for r in rows:
            den = lcm(*[x.denominator for x in r]); f.write(' '.join(str(int(x*den)) for x in r) + '\n')
        f.write('end\n' + extra)
if __name__ == '__main__':
    d, G = load(sys.argv[1]); H = [list(map(int, h)) for h in d['facet_vectors']]
    write_ine(rows_for_P(G, H), len(G), sys.argv[2])
