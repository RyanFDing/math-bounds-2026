# brute-force cross-check of the enumeration on random targets (box bound from G^{-1}_ii)
import sys, itertools, numpy as np
sys.path.insert(0, '.')
from lattools import *
for n in (9, 10):
    L = Lattice(load_gram('../../prestige-geo/chrom/lattice_28812.json', n))
    Gi = np.linalg.inv(L.Gf)
    rng = np.random.default_rng(1)
    for trial in range(3):
        t = rng.random(n) * 3
        r2 = 1.8
        w = np.sqrt(r2 * np.diag(Gi))
        rngs = [range(int(np.ceil(t[i] - w[i])), int(np.floor(t[i] + w[i])) + 1) for i in range(n)]
        C = np.array(list(itertools.product(*rngs)))
        X = C - t
        d = np.einsum('ij,jk,ik->i', X, L.Gf, X)
        bf = set(map(tuple, C[d <= r2]))
        C2, d2 = L.enum(t, r2)
        print(n, trial, len(C), len(bf), len(C2), bf == set(map(tuple, C2)))
