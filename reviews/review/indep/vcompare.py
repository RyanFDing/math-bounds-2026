"""Compare canonical vertex lists; exact max |x|^2 over a list; check that deep-hole vertices found by deephole.py
(y - p for every nearest lattice point p) are in the list.
usage: vcompare.py A_canon B_canon|- [deephole_json ...]"""
import sys, json
from fractions import Fraction as F
sys.path.insert(0, '.')
from lattools import load_gram
G = load_gram('/home/user/idea-loop/prestige-geo/chrom/lattice_28812.json', 9)
GI = [[int(x * 2400) for x in r] for r in G]
assert all(F(GI[i][j], 2400) == G[i][j] for i in range(9) for j in range(9))
def load(p):
    return set(l.strip() for l in open(p))
A = load(sys.argv[1]); print(sys.argv[1], len(A))
if sys.argv[2] != '-':
    B = load(sys.argv[2]); print(sys.argv[2], len(B))
    print('equal sets:', A == B, ' A-B:', len(A - B), ' B-A:', len(B - A))
best = None; cnt = 0; neg_ok = True
from collections import Counter
top = Counter()
for s in A:
    v = list(map(int, s.split())); D, c = v[0], v[1:]
    nrm = F(sum(c[i] * GI[i][j] * c[j] for i in range(9) for j in range(9) if c[i] and c[j]), 2400 * D * D)
    top[nrm] += 1
    if best is None or nrm > best: best = nrm
print('exact max |x|^2 over', sys.argv[1], '=', best, float(best))
print('top 5 norms with multiplicities:', [(str(k), m) for k, m in sorted(top.items(), reverse=True)[:5]])
print('closed under -I:', all(' '.join([s.split()[0]] + [str(-int(t)) for t in s.split()[1:]]) in A for s in A))
for p in sys.argv[3:]:
    dj = json.load(open(p)); miss = 0; tot = 0
    from math import lcm
    for key, rep in dj['reps'].items():
        y = [F(t) for t in rep['y']]
        for q in rep['nearest']:
            x = [y[i] - q[i] for i in range(9)]
            den = 1
            for t in x: den = lcm(den, t.denominator)
            s = ' '.join(map(str, [den] + [int(t * den) for t in x]))
            tot += 1
            if s not in A: miss += 1
    print(p, ': deep-hole-derived vertices', tot, 'missing from list:', miss)
