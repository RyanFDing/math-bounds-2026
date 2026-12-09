"""Voronoi-relevant vectors by Voronoi's criterion (own code): v != 0 is relevant iff +-v are the only shortest vectors
of the coset v + 2L.  Enumerate all lattice vectors with |v|^2 <= B (float enumeration with margin, then exact integer norms
scaled by the common denominator); if every one of the 2^n - 1 nonzero classes of L/2L contains an enumerated vector,
then every class's minimum m_C <= B and all vectors of norm m_C in it were enumerated (exactness of the class minima).
usage: relevant.py N B [compare_json] [out_json]"""
import sys, json
import numpy as np
from math import lcm
sys.path.insert(0, '.')
from lattools import *
N = int(sys.argv[1]); B = float(sys.argv[2])
L = Lattice(load_gram('/home/user/idea-loop/prestige-geo/chrom/lattice_28812.json', N))
D = 1
for r in L.G:
    for x in r: D = lcm(D, x.denominator)
GI = np.array([[int(x * D) for x in r] for r in L.G], dtype=object)
C, d = L.enum(np.zeros(N), B + 1e-6, maxout=2000000)
print('enumerated', len(C), 'vectors with |v|^2 <=', B)
classes = {}
for c in C:
    if not c.any(): continue
    ci = [int(v) for v in c]
    nrm = sum(ci[i] * GI[i][j] * ci[j] for i in range(N) for j in range(N) if ci[i] and ci[j])   # exact D*|v|^2
    if nrm > int(B * D) + 1: continue
    key = tuple(v % 2 for v in ci)
    if not any(key): continue   # class 2L itself is not used
    e = classes.get(key)
    if e is None or nrm < e[0]:
        classes[key] = [nrm, [tuple(ci)]]
    elif nrm == e[0]:
        e[1].append(tuple(ci))
print('classes covered:', len(classes), 'of', 2 ** N - 1)
assert len(classes) == 2 ** N - 1
rel = []
from collections import Counter
hist = Counter()
for key, (nrm, vs) in classes.items():
    hist[len(vs)] += 1
    if len(vs) == 2:
        rel.extend(vs)
mx = max(e[0] for e in classes.values())
print('max class min norm =', F(mx, D), ' class-size histogram', dict(sorted(hist.items())))
print('relevant vectors:', len(rel), ' norms:', sorted(Counter(str(F(sum(a[i]*GI[i][j]*a[j] for i in range(N) for j in range(N)), D)) for a in rel).items()))
if len(sys.argv) > 3 and sys.argv[3] != '-':
    H = set(map(tuple, json.load(open(sys.argv[3]))['facet_vectors']))
    R = set(rel)
    print('compare with facet list:', len(H), 'equal:', H == R, ' missing from H:', len(R - H), ' extra in H:', len(H - R))
if len(sys.argv) > 4:
    json.dump({'N': N, 'B': B, 'relevant': sorted(rel)}, open(sys.argv[4], 'w'))
