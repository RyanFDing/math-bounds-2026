#!/usr/bin/env python3
"""Second, independently written checker for van der Waerden colourings (same file format as vdw_verify.py).
Different method on purpose: numpy array comparison per common difference d instead of big-integer bitmasks.
For every d >= 1 and every start a: the k_c positions a, a+d, ..., a+(k_c-1)d must not all have colour c.
Exit code 0 iff VALID.
"""
import sys
import numpy as np

toks = open(sys.argv[1]).read().split()
n, r = int(toks[0]), int(toks[1])
ks = [int(t) for t in toks[2:2 + r]]
s = ''.join(toks[2 + r:])
assert len(s) == n, 'length %d != n %d' % (len(s), n)
A = '0123456789abcdefghijklmnopqrstuvwxyz'
col = np.array([A.index(ch) for ch in s], dtype=np.int16)
assert col.max() < r
kmin, kmax = min(ks), max(ks)
karr = np.array(ks, dtype=np.int16)
bad = None
d = 1
while (kmin - 1) * d <= n - 1 and bad is None:
    # run[a] = number of consecutive equal-colour terms a, a+d, ... (capped at kmax)
    L = n - d
    eq = col[:L] == col[d:]              # eq[a]: colour(a) == colour(a+d)
    same = eq.copy()
    length = np.ones(n, dtype=np.int16)
    length[:L] += same
    j = 2
    while j < kmax and j * d <= n - 1:
        same = same[:n - j * d] & eq[(j - 1) * d:(j - 1) * d + n - j * d]
        if not same.any():
            break
        length[:n - j * d] += same
        j += 1
    hit = np.nonzero(length >= karr[col])[0]
    if hit.size:
        bad = (int(hit[0]) + 1, d, int(col[hit[0]]))
    d += 1
if bad:
    print('INVALID: colour %d has an AP starting at %d with difference %d' % (bad[2], bad[0], bad[1])); sys.exit(1)
print('VALID (independent checker): n=%d r=%d k=%s -> w > %d' % (n, r, sorted(set(ks)), n)); sys.exit(0)
