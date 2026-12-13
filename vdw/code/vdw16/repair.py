#!/usr/bin/env python3
# SAT repair of a near-solution: free the points of all monochromatic APs, their blockers, and random 2nd-level blockers; CaDiCaL.
# usage: repair.py NEARFILE r seed OUT [k list] [budget]
import sys, random, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
from lns import load, blockers, sat, check, D
col = load(sys.argv[1]); r = int(sys.argv[2]); rng = random.Random(int(sys.argv[3])); out = sys.argv[4]
ks = [int(x) for x in (sys.argv[5] if len(sys.argv) > 5 else '0,500,1500,3000').split(',')]
budget = int(sys.argv[6]) if len(sys.argv) > 6 else 300000
L = len(col)
bad = set()
for d in range(1, L // 2 + 1):
    for a in range(L - 2 * d):
        if col[a] == col[a + d] == col[a + 2 * d]: bad |= {a, a + d, a + 2 * d}
print('L', L, 'conflict points', len(bad), flush=True)
B1 = set(bad)
for p in bad: B1 |= blockers(col, L, p)
for k in ks:
    for rep in range(3 if k else 1):
        F = set(B1)
        if k:
            cand = set()
            for q in rng.sample(sorted(B1), min(len(B1), max(1, k // 40))): cand |= blockers(col, L, q)
            cand -= F; F |= set(rng.sample(sorted(cand), min(k, len(cand))))
        t0 = time.time(); res, o = sat(col, r, L, F, budget)
        print(f'k={k} rep={rep} free={len(F)} res={res} t={time.time()-t0:.1f}', flush=True)
        if res:
            assert check(o)
            open(out, 'w').write(f"{L} {r} " + ' '.join(['3'] * r) + '\n' + ''.join(D[x] for x in o) + '\n'); print('REPAIRED', L); sys.exit(0)
print('FAILED'); sys.exit(1)
