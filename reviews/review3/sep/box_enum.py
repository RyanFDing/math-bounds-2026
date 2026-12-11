"""Second, structurally independent count: exhaustive box enumeration (no Fincke-Pohst), exact int64 arithmetic.
Box: |z_i| <= isqrt(floor(cutoff * (G^-1)_ii)) is necessary for z^T G z <= cutoff (Cauchy-Schwarz in the dual)."""
import math, time, itertools
import numpy as np
from fractions import Fraction as F
from exactlib import *
t0 = time.time()
L11 = load('d11/lattice_115248.json'); G11 = gram_of(L11['gram']); S11 = L11['sub']
DC = load('d11/dcert_115248.json'); cutoff = F(DC['cutoff'])
Gs = congruence([[F(x) for x in r] for r in S11], G11)
T, G = lll_gram(Gs, F(3, 4))
Gi = inverse(G)
b = [math.isqrt(math.floor(cutoff * Gi[i][i])) for i in range(11)]
den = 1
for r in G:
    for x in r:
        den = den * x.denominator // math.gcd(den, x.denominator)
Gint = np.array([[int(x * den) for x in r] for r in G], dtype=object)
R = cutoff * den
assert R.denominator == 1; R = int(R)
# overflow guard: |z^T Gint z| <= sum |Gint_ij| b_i b_j
worst = sum(abs(int(Gint[i, j])) * b[i] * b[j] for i in range(11) for j in range(11))
print('box', b, 'size', math.prod(2 * x + 1 for x in b), 'den', den, 'worst |q|', worst, '< 2^62:', worst < 2**62)
assert worst < 2**62
Gi64 = np.array(Gint, dtype=np.int64)
# split: outer = first 3 coords (python loop), inner = last 8 coords (numpy grid)
inner_axes = [np.arange(-x, x + 1, dtype=np.int64) for x in b[3:]]
grid = np.array(list(itertools.product(*inner_axes)), dtype=np.int64)  # (N, 8)
Gin = Gi64[3:, 3:]
qin = np.einsum('ni,ij,nj->n', grid, Gin, grid)
cross = grid @ Gi64[3:, :3]  # (N,3)
found = []
for zo in itertools.product(*[range(-x, x + 1) for x in b[:3]]):
    zo = np.array(zo, dtype=np.int64)
    qo = int(zo @ Gi64[:3, :3] @ zo)
    q = qin + 2 * (cross @ zo) + qo
    idx = np.nonzero(q < R)[0]
    for k in idx:
        z = [int(x) for x in zo] + [int(x) for x in grid[k]]
        found.append(z)
vs = set()
for z in found:
    if any(z):
        v = vecmat(vecmat(z, T), S11)
        assert ip(v, G11, v) < cutoff  # exact re-confirmation
        vs.add(tuple(v))
print('box enumeration: %d nonzero vectors with v.v < %s (%.1fs)' % (len(vs), cutoff, time.time() - t0))
import json
ref = json.load(open('/home/user/idea-loop/review3/sep/sep_results.json'))['vectors']
refset = set(tuple(v) for v in ref) | set(tuple(-x for x in v) for v in ref)
print('identical to Fincke-Pohst set (both signs):', vs == refset)
