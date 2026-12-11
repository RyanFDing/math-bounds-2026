# review3: compare the own-BFS vertex set (orbit reps expanded by C6) with the lrs/mplrs vertex set, exactly.
import sys, numpy as np, hashlib
sys.path.insert(0, 'closure'); from common import W, n
Q = np.load(sys.argv[1]); L = np.load(sys.argv[2])
imgs = []; C = Q[:, 1:]
for k in range(3):
    imgs.append(np.concatenate([Q[:, :1], C], 1)); imgs.append(np.concatenate([Q[:, :1], -C], 1)); C = C @ W.T
E = np.concatenate(imgs, 0)
g = np.gcd.reduce(E, axis=1); assert (g == 1).all(), 'images not in lowest terms'
Eu = np.unique(E, axis=0); Lu = np.unique(L, axis=0)
print('BFS orbits', len(Q), ' expanded', len(E), ' distinct', len(Eu), ' (all orbits of size 6:', len(Eu) == 6*len(Q), ')')
print('lrs points', len(L), ' distinct', len(Lu))
same = Eu.shape == Lu.shape and (Eu == Lu).all()
print('IDENTICAL SETS:', same)
if not same:
    a = set(map(bytes, Eu)); b = set(map(bytes, Lu)); print('only BFS', len(a - b), ' only lrs', len(b - a))
print('sha256 of sorted canonical set (int64 rows [D,C]):', hashlib.sha256(Eu.tobytes()).hexdigest())
