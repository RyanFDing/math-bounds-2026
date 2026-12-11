# review3: exact checks of a vertex list K (rows [D, C], point C/D in lattice coords) for P = {B D + A.C >= 0}:
# no duplicates; every point in P; set invariant under W and -I; exact max of x^T G x; orbit reps.
import sys, numpy as np
from fractions import Fraction as F
sys.path.insert(0, 'closure'); from common import *
from dd import rank_mod
K = np.load(sys.argv[1]); N0 = len(K)
Ku = np.unique(K, axis=0); print('points', N0, 'distinct', len(Ku), 'duplicates', N0 - len(Ku)); K = Ku; N = len(K)
assert (K[:, 0] > 0).all()
# bounds for int64 safety
cmax = int(np.abs(K[:, 1:]).max()); dmax = int(K[:, 0].max())
assert int(np.abs(A).max())*cmax*n + int(np.abs(B).max())*dmax < 2**62, 'int64 bound'
minval = None; tight_cnt = np.zeros(N, dtype=np.int64); bad_rank = 0; exact_fallback = 0; nonvertex = 0
P1 = 2147483647
for s in range(0, N, 20000):
    blk = K[s:s+20000]; vals = blk[:, 1:] @ A.T + blk[:, :1] * B[None, :]
    mv = int(vals.min()); minval = mv if minval is None else min(minval, mv)
    tz = (vals == 0); tight_cnt[s:s+len(blk)] = tz.sum(1)
print('min slack value over all points and rows (must be >= 0):', minval, ' points with < 10 tight rows:', int((tight_cnt < n).sum()))
# tight rank 10 (vertex) is certified per orbit representative in closure.py (rank is invariant under the isometries W, -I, which preserve P)
import collections; print('tight-count histogram:', sorted(collections.Counter(tight_cnt.tolist()).items()))
# hash index for exact lookup
rng = np.random.default_rng(12345); M1 = rng.integers(1, 2**63, size=n+1, dtype=np.uint64) | np.uint64(1)
def h(X): return (X.astype(np.uint64) * M1[None, :]).sum(1)
hk = h(K); order = np.argsort(hk, kind='stable'); hs = hk[order]
def lookup(X):
    hx = h(X); pos = np.searchsorted(hs, hx); posc = np.minimum(pos, len(hs)-1)
    cand = order[posc]; found = (hs[posc] == hx) & (K[cand] == X).all(1); idx = np.where(found, cand, -1)
    for j in np.nonzero(~found & (hs[posc] == hx))[0]:      # equal hash, different row: scan the run (exact)
        p = pos[j]
        while p < len(hs) and hs[p] == hx[j]:
            if (K[order[p]] == X[j]).all(): found[j] = True; idx[j] = order[p]; break
            p += 1
    return found, idx
def norm_rows(X):
    g = np.gcd.reduce(X, axis=1); return X // g[:, None]
imgs = []
Ci = K[:, 1:]
for k in range(3):
    imgs.append(Ci)
    Ci = Ci @ W.T
inv_ok = True; img_idx = []
for k in range(3):
    for sgn in (1, -1):
        X = np.concatenate([K[:, :1], sgn*imgs[k]], axis=1)
        f, ix = lookup(X); img_idx.append(ix)
        print('image W^%d * %+d : all present = %s (missing %d)' % (k, sgn, f.all(), (~f).sum())); inv_ok &= bool(f.all())
# orbit reps: smallest index in the orbit
if inv_ok:
    allix = np.stack(img_idx, 1); reps = np.nonzero(allix.min(1) == np.arange(N))[0]
    sizes = np.array([len(set(r)) for r in allix[reps]]); print('orbits', len(reps), 'orbit sizes', collections.Counter(sizes.tolist()), 'sum', sizes.sum())
    np.save(sys.argv[2], K[reps])
# exact max norm
Gf = np.array([[x/Gden for x in r] for r in GI]); Xf = K[:, 1:] / K[:, :1]; nf = np.einsum('ij,jk,ik->i', Xf, Gf, Xf)
mx = nf.max(); cand = np.nonzero(nf > mx - 1e-9)[0]
ex = [F(sum(int(K[i, 1+a])*GI[a][b]*int(K[i, 1+b]) for a in range(n) for b in range(n)), Gden*int(K[i, 0])**2) for i in cand]
R2 = max(ex); print('exact max x^T G x =', R2, '~', float(R2), ' attained at', sum(e == R2 for e in ex), 'points;', len(cand), 'candidates within 1e-9')
print('VERTEX COUNT', N)
