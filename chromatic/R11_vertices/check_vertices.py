# Read the orbit representatives of the vertices of P (L10_28812), expand each orbit under C6 = <W, -I>,
# and recompute the canonical sha256 of the full vertex set.  Also checks, exactly, that every point lies in P
# and recomputes the exact max of x^T G x (the squared covering-radius bound).
# Usage: python3 check_vertices.py [archive dir, default: this script's dir]
# Needs python3 + numpy.  Peak memory about 3.5 GB.
import sys, os, glob, lzma, json, hashlib
from fractions import Fraction as F
from math import gcd, lcm
import numpy as np

HERE = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
EXPECT_REPS, EXPECT_VERTS = 1902716, 11416296
EXPECT_SHA = '74d045c641caee9f3c13ff05b754f82932e7e70fb1e7ce65c6fb64d22ac73686'
EXPECT_R2 = F(24660631, 15595200)

def lexsorted(X):  # row order = lexicographic on signed int64 rows (same order as np.unique(X, axis=0))
    return X[np.lexsort(X.T[::-1])]

parts = sorted(glob.glob(os.path.join(HERE, 'orbit_reps*.txt.xz')))
assert parts, 'no orbit_reps*.txt.xz files in ' + HERE
Q = np.concatenate([np.loadtxt(lzma.open(p, 'rt'), dtype=np.int64, ndmin=2) for p in parts])
print('files', [os.path.basename(p) for p in parts], ' orbit representatives', len(Q))
n = Q.shape[1] - 1; assert n == 10
assert (Q[:, 0] > 0).all(), 'D must be > 0'
assert (np.gcd.reduce(Q, axis=1) == 1).all(), 'rows not in lowest terms'

d = json.load(open(os.path.join(HERE, 'L10_28812.covrad.json')))
G = [[F(x) for x in r] for r in d['gram']]; H = [list(map(int, h)) for h in d['facet_vectors']]
W = np.array(json.load(open(os.path.join(HERE, 'W_isometry.json')))['W'], dtype=np.int64)
Gd = lcm(*[x.denominator for r in G for x in r]); GI = np.array([[int(x*Gd) for x in r] for r in G], dtype=object)
Wo = W.astype(object)
assert (Wo.T @ GI @ Wo == GI).all(), 'W is not an isometry of G'
assert (Wo @ Wo + Wo + np.eye(n, dtype=int) == 0).all(), 'W^2 + W + I != 0'
Hs = {tuple(h) for h in H}
assert all(tuple(-x for x in h) in Hs and tuple(int(x) for x in Wo @ np.array(h, dtype=object)) in Hs for h in H), 'H not closed under W, -I'
print('W: isometry of G, order 3, permutes H; H = -H  -> P is invariant under C6')

# P = {x : 2 x.G.h <= h.G.h for all h in H}; for x = C/D the row is  hh*D - 2 (G h).C >= 0, scaled to integers
rows = []
for h in H:
    Gh = [sum(G[i][j]*h[j] for j in range(n)) for i in range(n)]; hh = sum(a*b for a, b in zip(h, Gh))
    r = [hh] + [-2*x for x in Gh]; den = lcm(*[x.denominator for x in r]); rows.append([int(x*den) for x in r])
A = np.array([r[1:] for r in rows], dtype=np.int64); B = np.array([r[0] for r in rows], dtype=np.int64)
assert int(np.abs(A).max())*int(np.abs(Q[:, 1:]).max())*n + int(np.abs(B).max())*int(Q[:, 0].max()) < 2**62, 'int64 bound'
minslack = min(int((Q[s:s+20000, 1:] @ A.T + Q[s:s+20000, :1] * B).min()) for s in range(0, len(Q), 20000))
print('min slack over all representatives and all', len(rows), 'rows (must be >= 0):', minslack); assert minslack >= 0

# expand orbits: (D, +-C), (D, +-W C), (D, +-W^2 C)
imgs = []; C = Q[:, 1:]
for k in range(3):
    imgs.append(np.concatenate([Q[:, :1], C], 1)); imgs.append(np.concatenate([Q[:, :1], -C], 1)); C = C @ W.T
E = lexsorted(np.concatenate(imgs, 0)); del imgs, C
distinct = 1 + int((E[1:] != E[:-1]).any(1).sum())
print('expanded', len(E), ' distinct', distinct)
assert distinct == len(E) == 6*len(Q), 'orbits overlap or have size < 6'
sha = hashlib.sha256()
for s in range(0, len(E), 1 << 20): sha.update(np.ascontiguousarray(E[s:s+(1 << 20)]).astype('<i8').tobytes())
hx = sha.hexdigest(); print('sha256 of sorted canonical set (int64 little-endian rows [D,C]):', hx)

# exact max of x^T G x (W, -I are isometries, so the representatives suffice)
Gf = np.array([[float(x) for x in r] for r in G]); Xf = Q[:, 1:] / Q[:, :1]; nf = np.einsum('ij,jk,ik->i', Xf, Gf, Xf)
cand = np.nonzero(nf > nf.max() - 1e-9)[0]
ex = [F(int(sum(int(Q[i, 1+a])*GI[a][b]*int(Q[i, 1+b]) for a in range(n) for b in range(n))), Gd*int(Q[i, 0])**2) for i in cand]
R2 = max(ex); print('exact max x^T G x =', R2, '~', float(R2), ' attained by', sum(e == R2 for e in ex), 'representatives')

ok = len(Q) == EXPECT_REPS and len(E) == EXPECT_VERTS and hx == EXPECT_SHA and R2 == EXPECT_R2
print('ALL CHECKS PASS' if ok else 'MISMATCH with the published values'); sys.exit(0 if ok else 1)
