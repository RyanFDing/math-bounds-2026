#!/usr/bin/env python3
"""review2 Part B: independent exact check of the separation part of chi(R^10) <= 21609.
Written from the mathematics (SPEC.md colouring lemma, FORMATS.md part 2); no producer code reused.
usage: python3 sep_check.py  (run from repo root)"""
import json, math, sys, time
from fractions import Fraction as F
import numpy as np
import flint

T0 = time.time()
ROOT = 'prestige-geo/chrom/'
L = json.load(open(ROOT + 'lattice_21609.json'))
D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else ROOT + 'dcert/dcert_21609.json'))   # optional arg: alternative dcert (negative tests)
C = json.load(open(ROOT + 'covrad/outL10_21609/L10_21609.covrad.json'))
FA = json.load(open(ROOT + 'covrad/outL10_21609/L10_21609.facets.json'))
n = 10
res = []
def rec(name, ok, detail=''):
    res.append((name, bool(ok))); print(('PASS ' if ok else 'FAIL ') + name + ' | ' + str(detail), flush=True)

G = [[F(x) for x in r] for r in L['gram']]
S = [[int(x) for x in r] for r in L['sub']]
# ---- consistency of the data files
rec('B0a dcert gram == lattice gram', [[F(x) for x in r] for r in D['gram']] == G)
rec('B0b dcert sub == lattice sub', [[int(x) for x in r] for r in D['sub']] == S)
rec('B0c covrad gram == lattice gram (R2 belongs to this lattice)', [[F(x) for x in r] for r in C['gram']] == G)
rec('B0d facets gram == lattice gram, facets lists equal', [[F(x) for x in r] for r in FA['gram']] == G and FA['facet_vectors'] == C['facet_vectors'])
rec('B0e dcert index == lattice index == 21609', int(D['index']) == int(L['index']) == 21609)

# ---- B1 Gram symmetric positive definite: Sylvester (all leading principal minors > 0, exact via flint)
sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
Gq = flint.fmpq_mat(n, n, [flint.fmpq(x.numerator, x.denominator) for r in G for x in r])
minors = []
for k in range(1, n+1):
    M = flint.fmpq_mat(k, k, [Gq[i, j] for i in range(k) for j in range(k)])
    minors.append(M.det())
rec('B1 Gram symmetric and positive definite (Sylvester, exact)', sym and all(m > 0 for m in minors),
    f'symmetric={sym}; leading minors min={min(float(str_to_f) for str_to_f in [F(int(m.p), int(m.q)) for m in minors]):.6g}; det G={minors[-1]}')

# ---- B2 |det sub| = 21609 (exact integer determinant)
Sz = flint.fmpz_mat(n, n, [x for r in S for x in r])
dS = int(Sz.det())
rec('B2 |det sub| = 21609', abs(dS) == 21609, f'det sub = {dS}')

# ---- B3 constants
R2 = F(157285879, 91411200)
rec('B3a covrad R2_upper == 157285879/91411200 (the value reviewed)', F(C['R2_upper']) == R2, C['R2_upper'])
U = F(D['U']); Lw = F(D['Lw']); cut = F(D['cutoff'])
rec('B3b U = 69/10, Lw = 139/20, cutoff = 28 in dcert', (U, Lw, cut) == (F(69, 10), F(139, 20), F(28)), (str(U), str(Lw), str(cut)))
rec('B3c U >= 4*R2 (diam^2 = 4R^2 <= U)', U >= 4*R2, f'4*R2 = {4*R2} = {float(4*R2):.9f}; U-4R2 = {float(U-4*R2):.6g}')
rec('B3d Lw > U', Lw > U, f'Lw-U = {Lw-U}')
# cutoff >= (sqrt Lw + sqrt U)^2  <=>  cutoff - Lw - U >= 2 sqrt(Lw U)  <=>  m >= 0 and m^2 >= 4 Lw U  (both sides >= 0)
m = cut - Lw - U
rec('B3e cutoff >= (sqrt Lw + sqrt U)^2 (exact by squaring: m=cutoff-Lw-U>=0, m^2>=4LwU)', m >= 0 and m*m >= 4*Lw*U,
    f'm={m}, m^2={m*m}, 4LwU={4*Lw*U}; float (sqrtLw+sqrtU)^2={(math.sqrt(Lw)+math.sqrt(U))**2:.6f}')

# ---- B4 enumeration of nonzero v in G10 with |v|^2 < 28
# Gram of G10 in sub coordinates: Q = S G S^T (exact rationals); scale to integers.
Q = [[sum(S[i][a]*G[a][b]*S[j][b] for a in range(n) for b in range(n)) for j in range(n)] for i in range(n)]
qden = 1
for r in Q:
    for x in r: qden = qden*x.denominator//math.gcd(qden, x.denominator)
Qi = [[int(x*qden) for x in r] for r in Q]
CUT = cut*qden                         # integer test: x^T Qi x < CUT
assert CUT.denominator == 1; CUT = int(CUT)

# Method 1: Fincke-Pohst with exact rational LDL^T (Q = L D L^T, enumerate last coordinate first), exact interval bounds via isqrt
dd = [F(0)]*n; mu = [[F(0)]*n for _ in range(n)]
A = [r[:] for r in Q]
for i in range(n):          # Cholesky-like: q(x) = sum_i dd[i] (x_i + sum_{j>i} mu[i][j] x_j)^2
    dd[i] = A[i][i]; assert dd[i] > 0
    for j in range(i+1, n): mu[i][j] = A[i][j]/dd[i]
    for j in range(i+1, n):
        for k in range(i+1, n): A[j][k] = A[j][k] - mu[i][j]*dd[i]*mu[i][k]
# check the decomposition exactly
for i in range(n):
    for j in range(n):
        s = sum(dd[k]*(F(1) if k == i else (mu[k][i] if k < i else F(0)))*(F(1) if k == j else (mu[k][j] if k < j else F(0))) for k in range(n))
        assert s == Q[i][j], 'LDL mismatch'
def int_range(center, rad2):
    """all integers y with (y-center)^2 <= rad2 (exact, Fractions)"""
    if rad2 < 0: return []
    # y in [center - sqrt(rad2), center + sqrt(rad2)]; use generous float bounds and exact filter
    r = math.isqrt(int(rad2) + 1) + 1
    lo = math.floor(center) - r - 1; hi = math.ceil(center) + r + 1
    return [y for y in range(lo, hi+1) if (y - center)**2 <= rad2]
fp = []
x = [0]*n
def rec_enum(i, rem):     # rem = cut - sum_{k>i} dd[k](...)^2 ; strict < handled at the end
    if i < 0:
        fp.append(tuple(x)); return
    c = -sum(mu[i][j]*x[j] for j in range(i+1, n))
    for y in int_range(c, rem/dd[i]):
        x[i] = y; rec_enum(i-1, rem - dd[i]*(y-c)**2)
    x[i] = 0
t = time.time(); rec_enum(n-1, cut)
def qn(xs): return sum(xs[i]*Qi[i][j]*xs[j] for i in range(n) for j in range(n))
set1 = {xs for xs in fp if any(xs) and qn(xs) < CUT}
t1 = time.time()-t

# Method 2: brute force over the box |x_i| <= b_i, b_i = max{b : b^2 <= cut*(Q^-1)_ii} (exact), int64 vectorised
Qq = flint.fmpq_mat(n, n, [flint.fmpq(x.numerator, x.denominator) for r in Q for x in r]); Qinv = Qq.inv()
b = []
for i in range(n):
    v = cut*F(int(Qinv[i, i].p), int(Qinv[i, i].q)); k = 0
    while (k+1)**2 <= v: k += 1
    b.append(k)
t = time.time()
Qn = np.array(Qi, dtype=np.int64)
assert int(np.abs(Qn).max())*sum(b)**2 < 2**62
inner = [np.arange(-b[i], b[i]+1) for i in range(5, n)]
Yin = np.array(np.meshgrid(*inner, indexing='ij')).reshape(n-5, -1).T.astype(np.int64)   # last 5 coords
set2 = set()
import itertools
for head in itertools.product(*[range(-b[i], b[i]+1) for i in range(5)]):
    X = np.concatenate([np.tile(np.array(head, dtype=np.int64), (Yin.shape[0], 1)), Yin], axis=1)
    qv = np.einsum('ij,jk,ik->i', X, Qn, X)
    for row in X[qv < CUT]:
        if row.any(): set2.add(tuple(int(a) for a in row))
t2 = time.time()-t
rec('B4a enumeration: Fincke-Pohst (exact) == box brute force (exact int64)', set1 == set2 and len(set1) > 0,
    f'FP {len(set1)} vectors ({t1:.1f}s); box {len(set2)} vectors, box bounds {b}, {np.prod([2*k+1 for k in b])} points ({t2:.1f}s)')
rec('B4b enumeration symmetric under x -> -x', all(tuple(-a for a in xs) in set1 for xs in set1))
# vectors in L10 coordinates, canonical sign (first nonzero > 0), with exact norms
def tolat(xs): return tuple(sum(xs[i]*S[i][j] for i in range(n)) for j in range(n))
def canon(v):
    f0 = next(a for a in v if a != 0); return v if f0 > 0 else tuple(-a for a in v)
def gip(a, bb): return sum(a[i]*G[i][j]*bb[j] for i in range(n) for j in range(n))
vecs = {}
for xs in set1:
    v = tolat(xs); nr = gip(v, v); assert nr == F(qn(xs), qden)
    vecs[canon(v)] = nr
minnorm = min(vecs.values())
rec('B4c count up to sign', True, f'{len(set1)} nonzero vectors, {len(vecs)} up to sign; min |v|^2 = {minnorm} = {float(minnorm):.6f}; max |v|^2 = {float(max(vecs.values())):.6f}')

# ---- B5 certificates (FORMATS.md part 2)
def in_G10(v):
    sol = flint.fmpq_mat(n, n, [x for r in S for x in r]).transpose().solve(flint.fmpq_mat(n, 1, list(v)))
    return all(sol[i, 0].q == 1 for i in range(n))
certs = {}; dup = 0; notin = 0
for e in D['certs']:
    v = tuple(int(a) for a in e['v']); assert all(type(a) is int for a in e['v'])
    if not in_G10(v): notin += 1
    k = canon(v); dup += k in certs; certs[k] = e
missing = [k for k in vecs if k not in certs]; extra = [k for k in certs if k not in vecs]
rec('B5a every enumerated v (up to sign) has a certificate; no extras/dups; each cert v in G10', not missing and not extra and dup == 0 and notin == 0,
    f'certs={len(D["certs"])}, missing={len(missing)}, extra={len(extra)}, duplicates={dup}, cert v not in G10={notin}')
fails = []; ratios = {}; nh = 0
facset = {tuple(h) for h in C['facet_vectors']}; hnotfacet = 0
for k in vecs:
    e = certs.get(k)
    if e is None: continue
    v = [int(a) for a in e['v']]
    w = [F(0)]*n; beta = F(0); ok = True
    for h, mu_s in e['mu']:
        if not (isinstance(h, list) and len(h) == n and all(type(a) is int for a in h)): ok = False; break
        muv = F(mu_s)
        if muv < 0: ok = False; break
        nh += 1; hnotfacet += tuple(h) not in facset
        for i in range(n): w[i] += muv*h[i]
        beta += muv*gip(h, h)/2
    if not ok: fails.append((k, 'bad h/mu')); continue
    tt = gip(w, [F(a, 2) for a in v]) - beta
    ww = gip(w, w)
    if not (tt > 0 and ww > 0 and (2*tt)**2 >= Lw*ww): fails.append((k, 'inequality')); continue
    ratios[k] = (2*tt)**2/ww
mr = min(ratios.values()) if ratios else None
rec('B5b every certificate valid exactly (mu>=0, h integer, t>0, (2t)^2 >= Lw w.w)', not fails and len(ratios) == len(vecs),
    f'{len(ratios)}/{len(vecs)} valid, fails={fails[:3]}; min certified D^2 lower bound = {mr} = {float(mr):.9f}; '
    f'#at min = {sum(1 for r in ratios.values() if r == mr)}; h used={nh}, h not in facet list={hnotfacet}')
hist = {}
for r in ratios.values(): hist[float(r)] = hist.get(float(r), 0) + 1
print('certified D^2 lower bounds, smallest values:', sorted(hist.items())[:8])
print('RESULT:', 'ALL PASS' if all(ok for _, ok in res) else 'FAILURES: ' + '; '.join(nm for nm, ok in res if not ok), f'({time.time()-T0:.1f}s)')
