# review3: cross-check dd.extreme_rays against brute force (all 9-subsets, exact Fractions) on REAL tangent cones of P at sampled
# degenerate BFS vertices (11..14 tight rows) plus a few simple ones.
import sys, random, numpy as np
sys.path.insert(0, 'closure'); from common import A, B, AL
from dd import extreme_rays
from test_dd import brute
Q = np.load('big/bfs_reps.npy'); random.seed(7)
want = {10: 5, 11: 15, 12: 15, 13: 10, 14: 4}; got = {k: 0 for k in want}; ok = tot = 0
for i in random.sample(range(len(Q)), 20000):
    v = Q[i]; vals = A @ v[1:] + B * v[0]; t = np.nonzero(vals == 0)[0].tolist(); m = len(t)
    if m not in want or got[m] >= want[m]: continue
    T = [AL[r] for r in t]; r1 = set(tuple(x) for x in extreme_rays(T)); r2 = brute(T)
    got[m] += 1; tot += 1; ok += (r1 == r2); print(m, len(r1), len(r2), r1 == r2, flush=True)
    if all(got[k] >= want[k] for k in want): break
print('real cones: DD == brute force on', ok, 'of', tot, got)
