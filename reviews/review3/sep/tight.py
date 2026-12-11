"""Check 6(b): exact UPPER bounds on D(v)^2 via explicit points of the Voronoi cell V(L11).
For a cert (v, mu): take the support H of mu, the KKT point x = v/2 + sum_h a_h h with 2 x.h = h.h (h in a maximal independent
subset of H). If x is in V (checked exactly against ALL l in L11 with l.l <= 4 x.x, the only l that can cut x off),
then D(v)^2 = 4 dist(v/2,V)^2 <= 4 |v/2 - x|^2 (exact)."""
import json, math, time, sys
import numpy as np
from fractions import Fraction as F
from exactlib import *
t0 = time.time()
L11 = load('d11/lattice_115248.json'); G11 = gram_of(L11['gram'])
DC = load('d11/dcert_115248.json'); certs = DC['certs']; Lw = F(DC['Lw'])
n = 11
which = sys.argv[1] if len(sys.argv) > 1 else 'min'


def cert_bound(cert):
    w = [F(0)] * n; beta = F(0)
    for h, m in cert['mu']:
        m = F(m)
        for i in range(n): w[i] += m * h[i]
        beta += m * ip(h, G11, h) / 2
    s = ip(w, G11, [F(x, 2) for x in cert['v']]) - beta
    return (2 * s) ** 2 / ip(w, G11, w)


def kkt_point(cert):
    v2 = [F(x, 2) for x in cert['v']]
    H = []
    for h, m in cert['mu']:
        if F(m) > 0:
            cand = H + [h]
            M = congruence([[F(x) for x in r] for r in cand], G11)
            if det_frac(M) != 0:
                H = cand
    M = congruence([[F(x) for x in r] for r in H], G11)  # Gram of H
    # 2 (v2 + sum a_h h).h' = h'.h'  =>  sum_h a_h (h.h') = h'.h'/2 - v2.h'
    rhs = [ip(hp, G11, hp) / 2 - ip(v2, G11, hp) for hp in H]
    a = solve(M, rhs)
    x = list(v2)
    for ah, h in zip(a, H):
        for i in range(n): x[i] += ah * h[i]
    return x, H


bounds = [(cert_bound(c), i) for i, c in enumerate(certs)]
bounds.sort()
if which == 'min':
    sel = [i for b, i in bounds if b == bounds[0][0]]
else:
    sel = [i for b, i in bounds]
pts = []
for i in sel:
    x, H = kkt_point(certs[i])
    v2 = [F(y, 2) for y in certs[i]['v']]
    d = [x[k] - v2[k] for k in range(n)]
    up = 4 * ip(d, G11, d)
    pts.append((i, x, up, len(H), len(certs[i]['mu'])))
maxr = max(ip(p[1], G11, p[1]) for p in pts)
R = 4 * maxr
print('selected %d certs; max |x|^2 = %s ~ %.6f ; enumerating L11 vectors with l.l <= %.4f' % (len(sel), maxr, float(maxr), float(R)))
T, GL = lll_gram(G11, F(99, 100))
zs, nodes = enum_fp(GL, R)
ls = [vecmat(z, T) for z in zs if any(z)]
print('L11 vectors with l.l <= 4 max|x|^2: %d (%d nodes, %.1fs)' % (len(ls), nodes, time.time() - t0))
DG = 1
for r in G11:
    for y in r: DG = DG * y.denominator // math.gcd(DG, y.denominator)
Gint = [[int(y * DG) for y in r] for r in G11]
Lmat = np.array(ls, dtype=object)
Gobj = np.array(Gint, dtype=object)
LG = Lmat.dot(Gobj)                       # rows: Gint l
ll = np.array([sum(int(a) * int(b) for a, b in zip(row, l)) for row, l in zip(LG, ls)], dtype=object)  # D_G * l.l
res = []
for (i, x, up, nH, nmu) in pts:
    dx = 1
    for y in x: dx = dx * y.denominator // math.gcd(dx, y.denominator)
    X = np.array([int(y * dx) for y in x], dtype=object)
    lhs = 2 * LG.dot(X)                   # 2 D_G dx x.l
    rhs = dx * ll                         # D_G dx l.l
    inV = bool(np.all(lhs <= rhs))
    nact = int(np.sum(lhs == rhs))
    res.append((i, inV, up, nH, nmu, nact))
    cb = cert_bound(certs[i])
    print('cert %3d v=%s v.v=%s: x in V: %s  (active facets %d, |H| used %d of %d)  D^2 <= %s ~ %.6f ; cert lower bound %s'
          % (i, certs[i]['v'], ip(certs[i]['v'], G11, certs[i]['v']), inV, nact, nH, nmu, up, float(up), cb))
ok = [r for r in res if r[1]]
tight = [r for r in ok if r[2] == cert_bound(certs[r[0]])]
print('SUMMARY: %d points checked, %d in V, %d with upper bound == cert lower bound (D^2 determined exactly); %.1fs'
      % (len(res), len(ok), len(tight), time.time() - t0))
vals = sorted(set(r[2] for r in ok))
print('distinct exact D^2 upper bounds:', [str(u) for u in vals[:10]])
