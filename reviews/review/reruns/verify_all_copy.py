#!/usr/bin/env python3
"""Independent exact verifier for chi(R^10) <= 28812 (written from SPEC.md / FORMATS.md only)."""
import os, sys, json, ast, lzma, time, math
from fractions import Fraction as F
from math import isqrt, gcd
import numpy as np

BASE = '/home/user/idea-loop/prestige-geo/chrom'
RES = []          # (check, ok, detail)
T0 = time.time()
def rec(name, ok, detail=''):
    RES.append((name, bool(ok), detail, time.time()-T0))
    print(('PASS ' if ok else 'FAIL ') + name + ' | ' + detail, flush=True)

def load(p):
    return json.load(open(os.path.join(BASE, p)))
def mat(x):
    if isinstance(x, str): x = ast.literal_eval(x)
    return x
def frac_mat(x):
    return [[F(e) for e in r] for r in mat(x)]
def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]

def ldl_pivots(G):
    n = len(G); A = [r[:] for r in G]; piv = []
    for k in range(n):
        p = A[k][k]; piv.append(p)
        if p <= 0: return piv, False
        for i in range(k+1, n):
            f = A[i][k]/p
            for j in range(k, n): A[i][j] -= f*A[k][j]
    return piv, True

def det_frac(A):
    n = len(A); A = [r[:] for r in A]; d = F(1)
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None: return F(0)
        if p != k: A[k], A[p] = A[p], A[k]; d = -d
        d *= A[k][k]
        for i in range(k+1, n):
            f = A[i][k]/A[k][k]
            for j in range(k, n): A[i][j] -= f*A[k][j]
    return d

def solve(A, B):  # A X = B exact
    n = len(A); M = [A[i][:] + B[i][:] for i in range(n)]; m = len(B[0])
    for k in range(n):
        p = next(i for i in range(k, n) if M[i][k] != 0); M[k], M[p] = M[p], M[k]
        pv = M[k][k]; M[k] = [x/pv for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]; M[i] = [a-f*b for a, b in zip(M[i], M[k])]
    return [r[n:] for r in M]

# ------------------------------------------------------------------ A
lat = load('lattice_28812.json')
G = frac_mat(lat['gram']); n = 10
S = [[int(e) for e in r] for r in lat['sub']]
assert len(G) == 10 and all(len(r) == 10 for r in G)
sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
piv, pd = ldl_pivots(G)
rec('A1 G symmetric positive definite (exact LDL^T)', sym and pd, f'symmetric={sym}, min pivot={float(min(piv)):.6f}, all pivots>0={pd}')
dS = det_frac([[F(e) for e in r] for r in S])
rec('A2 |det sub| = 28812', abs(dS) == 28812, f'det={dS}')
cov = load('covrad/outL9/lattice_L9.covrad.json')
G9c = frac_mat(cov['gram'])
rec('A3 leading 9x9 block of G == covrad gram', G9c == [r[:9] for r in G[:9]] and cov['n'] == 9, 'exact equality of 81 entries')
A11 = [r[:8] for r in G[:8]]; A12 = [[G[i][j] for j in (8, 9)] for i in range(8)]
X = solve(A11, A12)
Sch = [[G[8+a][8+b] - sum(A12[i][a]*X[i][b] for i in range(8)) for b in range(2)] for a in range(2)]
s2 = Sch[0][0]; e2 = Sch[0][1]
e = int(2*e2/s2) if s2 != 0 else 0
okS = Sch[1][1] == s2 and Sch[1][0] == Sch[0][1] and s2 > 0 and e in (1, -1) and F(e, 2)*s2 == e2
rec('A4 Schur complement = s2*[[1,e/2],[e/2,1]]', okS, f's2={s2} ({float(s2):.6f}), e={e}')
Wd = load('W_isometry.json'); W = Wd['W']
okint = all(isinstance(x, int) for r in W for x in r) and len(W) == 10 and all(len(r) == 10 for r in W)
Wf = [[F(x) for x in r] for r in W]
isom = mm(mm(tr(Wf), G), Wf) == G
detW = det_frac(Wf)
Kfix = all(W[i][j] == 0 for j in range(8) for i in (8, 9))  # W b_j (j<=8) in span(b_1..b_8)
detK = det_frac([r[:8] for r in Wf[:8]])
col9 = [W[i][8] for i in range(10)]; col10 = [W[i][9] for i in range(10)]
t9 = [0]*8 + [0, 1]
t10 = [0]*8 + ([-1, -1] if e == -1 else [-1, 1])   # e=-1: -b9-b10 ; e=+1: -b9+b10
rec('A5 W integer, W^T G W = G, det=+-1', okint and isom and abs(detW) == 1, f'integer={okint}, isometry={isom}, det={detW}')
rec('A6 W fixes span(b1..b8) setwise; W b9=b10; W b10 matches e', Kfix and abs(detK) == 1 and col9 == t9 and col10 == t10,
    f'K-block zero below={Kfix}, det K-block={detK}, Wb9==b10:{col9==t9}, Wb10=={t10[8:]}:{col10==t10}')

# ------------------------------------------------------------------ B
tB = time.time()
Hs = np.array(cov['facet_vectors'], dtype=np.int64)
nf = Hs.shape[0]
assert Hs.shape == (nf, 9) and 'symmetry' not in cov
rec('B0 facet count, all integer, no symmetry key', nf == 692, f'{nf} facets; max|h entry|={int(np.abs(Hs).max())}; symmetry key absent')
den = 1
for r in G9c:
    for x in r: den = den*x.denominator//gcd(den, x.denominator)
Gi = np.array([[int(x*den) for x in r] for r in G9c], dtype=np.int64)
Ah = Hs @ Gi            # rows: den*(G9 h), exact int64 (tiny)
hh = np.einsum('ij,ij->i', Ah, Hs)  # den * h^T G9 h
t = time.time()
vf = os.path.join(BASE, 'covrad/outL9', cov['vertices_file'])
if not os.path.exists(vf): vf += '.xz'
raw = b''.join(l for l in lzma.open(vf, 'rb').read().splitlines(True) if not l.lstrip().startswith(b'#'))
nlines = raw.count(b'\n') + (0 if raw.endswith(b'\n') else 1)
arr = np.fromstring(raw, dtype=np.float64, sep=' ')   # integers < 2^53 parse exactly (checked below)
del raw
assert arr.size == nlines*10, (arr.size, nlines)
assert np.abs(arr).max() < 2**52
V = arr.reshape(-1, 10).astype(np.int64); del arr
Dv = V[:, 0]; C = V[:, 1:]
nv = V.shape[0]
print(f'  parsed {nv} vertices in {time.time()-t:.1f}s', flush=True)
# overflow bounds
maxD = int(Dv.max()); maxC = int(np.abs(C).max()); maxA = int(np.abs(Ah).max()); maxhh = int(hh.max())
bnd_slack = maxD*maxhh + 2*9*maxC*maxA
bnd_q = 9*maxC*int(np.abs(Gi).max())   # bound on |entries of C@Gi| (the quadratic form itself is done in float + exact Python ints)
okovf = bnd_slack < 2**62 and bnd_q < 2**62
rec('B1 int64 no-overflow bounds', okovf and Dv.min() > 0, f'max D={maxD}, max|c|={maxC}, slack bound {bnd_slack:.3e}, norm bound {bnd_q:.3e} (< 4.6e18)')
if not okovf: raise SystemExit('overflow bound failed; need bigints')
ntight = np.zeros(nv, dtype=np.int16)
minslack_neg = 0
tight_rows = []   # packed later
CH = 40000
tightmask = np.zeros((nv, nf), dtype=bool)
for s in range(0, nv, CH):
    c = C[s:s+CH]; d = Dv[s:s+CH]
    slack = d[:, None]*hh[None, :] - 2*(c @ Ah.T)    # = den * D * (h^T G h - 2 x.G h)... >=0 iff inside
    if (slack < 0).any(): minslack_neg += int((slack < 0).any(axis=1).sum())
    tightmask[s:s+CH] = (slack == 0)
ntight = tightmask.sum(axis=1)
rec('B2 every listed vertex satisfies all 692 inequalities', minslack_neg == 0, f'{nv} vertices; violating vertices={minslack_neg}')
# distinctness (normalise by gcd)
g = np.gcd.reduce(V, axis=1); Vn = V//g[:, None]
nd = np.unique(Vn, axis=0).shape[0]
rec('B3 vertices pairwise distinct', nd == nv, f'{nd} distinct of {nv}')
# rank 9 of tight set: rows h (rank of {G h} == rank of {h}); certify with a 9x9 subset with |det|>=1
rng = np.random.default_rng(12345)
Hf = Hs.astype(np.float64)
had = float(np.prod(np.linalg.norm(Hs.astype(float), axis=1).max()**9))
certified = np.zeros(nv, dtype=bool)
print('  rank test: Hadamard bound for 9x9 minors of h-rows <= %.3e (float det abs error << 0.5)' % had, flush=True)
assert had < 1e11
idx_all = np.arange(nv)
for k in np.unique(ntight):
    sel = idx_all[ntight == k]
    if k < 9: continue
    tidx = np.argsort(~tightmask[sel], axis=1, kind='stable')[:, :k]   # tight rows first
    for trial in range(30):
        todo = sel[~certified[sel]]
        if todo.size == 0: break
        ti = np.argsort(~tightmask[todo], axis=1, kind='stable')[:, :k]
        if trial == 0 and k == 9:
            pick = ti
        else:
            r = rng.random(ti.shape); order = np.argsort(r, axis=1)[:, :9]
            pick = np.take_along_axis(ti, order, axis=1)
        pick = pick[:, :9]
        M = Hf[pick]            # (m,9,9)
        dts = np.linalg.det(M)
        certified[todo[np.abs(dts) > 0.5]] = True
left = np.where(~certified & (ntight >= 9))[0]
# exact fallback for leftovers
def rank_exact(rows):
    M = [[F(x) for x in r] for r in rows]; rk = 0
    for c in range(9):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(rk+1, len(M)):
            if M[i][c] != 0:
                f = M[i][c]/M[rk][c]; M[i] = [a-f*b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
bad_rank = int((ntight < 9).sum())
fallback = 0
for i in left:
    if ntight[i] < 9: continue
    fallback += 1
    if rank_exact(Hs[tightmask[i]].tolist()) == 9: certified[i] = True
nrank_ok = int(certified.sum())
rec('B4 tight constraints have rank 9 at every vertex', nrank_ok == nv, f'{nrank_ok}/{nv} certified (exact fallback on {fallback}); tight count min/max={int(ntight.min())}/{int(ntight.max())}; non-simple={int((ntight>9).sum())}')
# max norm
R2 = F(cov['R2_upper'])
CG = C @ Gi
ratio = np.einsum('ij,ij->i', CG.astype(np.float64), C.astype(np.float64))/(float(den)*Dv.astype(np.float64)**2)
def qexact(i): return sum(int(CG[i, k])*int(C[i, k]) for k in range(9))
fm = ratio.max()
cand = np.where(ratio > fm*(1-1e-9))[0]
mx = max(F(qexact(i), den*int(Dv[i])**2) for i in cand)
# every vertex outside cand has float ratio < fm(1-1e-9) (rel. float error ~1e-15), hence < mx
below = float(R2)*(1-1e-9)
rec('B5 max_v c^T G9 c == R2_upper exactly', mx == R2, f'max={mx} (={float(mx):.9f}); R2_upper={R2}; candidates checked exactly={cand.size}; vertices at max={int(sum(1 for i in cand if F(qexact(i),den*int(Dv[i])**2)==mx))}')
rec('B6 vertex count', True, f'{nv} vertices, {nf} facets (completeness not checked here: relies on PPL comparison)  [B time {time.time()-tB:.1f}s]')
del tightmask

# ------------------------------------------------------------------ C
dc = load('dcert/dcert_28812.json')
Ucalc = 4*(R2 + s2/12)
Ud = F(dc['U']); Lw = F(dc['Lw']); cutoff = F(dc['cutoff'])
rec('C0 dcert gram/sub/index equal lattice file', frac_mat(dc['gram']) == G and [[int(x) for x in r] for r in mat(dc['sub'])] == S and int(dc['index']) == 28812, '')
rec('C1 U_calc = 4(R2+s2/12); dcert U >= U_calc', Ud >= Ucalc, f'U_calc={Ucalc} ({float(Ucalc):.6f}); dcert U={Ud}')
rec('C2 Lw > U', Lw > Ud, f'Lw={Lw}={float(Lw)}, U={float(Ud):.6f}')
m = cutoff - Lw - Ud
rec('C3 cutoff >= (sqrt Lw + sqrt U)^2  (exact: m>=0 and m^2>=4 Lw U)', m >= 0 and m*m >= 4*Lw*Ud, f'cutoff={cutoff}, (sqrtLw+sqrtU)^2={(math.sqrt(Lw)+math.sqrt(Ud))**2:.6f}')

# ------------------------------------------------------------------ D
tD = time.time()
Sf = [[F(x) for x in r] for r in S]
H = mm(mm(Sf, G), tr(Sf))      # Gram of G10 in its own basis
# LDL: H = sum_i d_i (x_i + sum_{j>i} q_ij x_j)^2
d = [F(0)]*n; qm = [[F(0)]*n for _ in range(n)]
A = [r[:] for r in H]
for i in range(n):
    d[i] = A[i][i]
    for j in range(i+1, n):
        qm[i][j] = A[i][j]/d[i]
    for j in range(i+1, n):
        for k in range(j, n):
            A[j][k] -= qm[i][j]*A[i][k]
            if k != j: A[k][j] = A[j][k]
assert all(x > 0 for x in d)
found = []
x = [0]*n
def rng_int(c, T):   # all integers y with (y-c)^2 <= T (exact)
    if T < 0: return range(0)
    r = math.sqrt(float(T)) if T < 1e300 else 1e150
    lo = math.floor(float(c) - r) - 2; hi = math.ceil(float(c) + r) + 2
    return [y for y in range(lo, hi+1) if (y-c)**2 <= T]
def rec_enum(i, rem):
    if i < 0:
        found.append(tuple(x)); return
    c = -sum(qm[i][j]*x[j] for j in range(i+1, n))
    T = rem/d[i]
    for y in rng_int(c, T):
        x[i] = y
        rec_enum(i-1, rem - d[i]*(y-c)**2)
    x[i] = 0
rec_enum(n-1, cutoff)        # prune with <= cutoff (superset); exact strict filter below
Sint = np.array(S, dtype=object)
vecs = {}
for xs in found:
    if not any(xs): continue
    v = tuple(int(sum(xs[i]*S[i][j] for i in range(n))) for j in range(n))
    nrm = sum(v[i]*sum(G[i][j]*v[j] for j in range(n)) for i in range(n))
    # cross-check the norm via H
    nrm2 = sum(xs[i]*sum(H[i][j]*xs[j] for j in range(n)) for i in range(n))
    assert nrm == nrm2
    if nrm < cutoff:
        first = next(a for a in v if a != 0)
        key = v if first > 0 else tuple(-a for a in v)
        vecs[key] = nrm
nvec_up_to_sign = len(vecs)
print(f'  enumerated {len(found)} points (<=cutoff, incl 0), {nvec_up_to_sign} nonzero strict <cutoff up to sign, {time.time()-tD:.1f}s', flush=True)
minnorm = min(vecs.values())
rec('D0 enumeration (exact Fincke-Pohst with exact rational pruning)', True, f'{2*nvec_up_to_sign} nonzero vectors with |v|^2<{cutoff} ({nvec_up_to_sign} up to sign); min |v|^2={minnorm}={float(minnorm):.4f}; time {time.time()-tD:.1f}s')
# certs
certs = {}
dup = 0; notin = 0
for c in dc['certs']:
    v = tuple(int(a) for a in c['v'])
    first = next(a for a in v if a != 0)
    key = v if first > 0 else tuple(-a for a in v)
    if key in certs: dup += 1
    certs[key] = c
missing = [k for k in vecs if k not in certs]
extra = [k for k in certs if k not in vecs]
rec('D1 every v (up to sign) has an entry', not missing, f'missing={len(missing)}, extra entries (not in enumeration)={len(extra)}, duplicates={dup}')
fails = []; minratio = None; minkey = None
def gip(a, b): return sum(a[i]*sum(G[i][j]*b[j] for j in range(n)) for i in range(n))
for key in vecs:
    c = certs.get(key)
    if c is None: continue
    v = [int(a) for a in c['v']]
    w = [F(0)]*n; beta = F(0); ok = True
    for h, mu in c['mu']:
        mu = F(mu)
        if mu < 0 or not all(isinstance(a, int) and not isinstance(a, bool) for a in h) or len(h) != n: ok = False; break
        for i in range(n): w[i] += mu*h[i]
        beta += mu*gip(h, h)/2
    if not ok: fails.append((key, 'mu<0 or h non-integer')); continue
    wGv = gip(w, v)/2
    tt = wGv - beta
    ww = gip(w, w)
    if not (tt > 0 and ww > 0 and (2*tt)**2 >= Lw*ww): fails.append((key, f't={float(tt)}, ratio={float((2*tt)**2/ww) if ww else None}')); continue
    r = (2*tt)**2/ww
    if minratio is None or r < minratio: minratio, minkey = r, key
rec('D2 all certificates valid (mu>=0, h integer, t>0, (2t)^2 >= Lw w^T G w)', not fails and not missing, f'{len(vecs)-len(fails)-len(missing)}/{len(vecs)} valid; failures={fails[:3]}; min (2t)^2/(w^T G w) = {minratio} = {float(minratio):.6f} (Lw={float(Lw)}) at v={minkey}')

# ------------------------------------------------------------------ PPL
pp = os.path.join(BASE, 'verify/ppl_L9.json')
if os.path.exists(pp):
    P = json.load(open(pp))
    rec('E PPL comparison (reported, not rerun)', P.get('sets_equal') is True, f"sets_equal={P.get('sets_equal')}, R2_max_ppl={P.get('R2_max_ppl')}")
else:
    rec('E PPL comparison', False, 'verify/ppl_L9.json does not exist (completeness of vertex list UNCONFIRMED)')

tot = time.time()-T0
allok = all(r[1] for r in RES if not r[0].startswith('E '))
with open('/home/user/idea-loop/review/reruns/REPORT_rerun.md', 'w') as f:
    f.write('# Independent verification report (verify2/verify_all.py)\n\n')
    f.write(f'Overall (A-D): **{"ALL PASS" if allok else "FAILURE"}**; total runtime {tot:.1f}s. Check E (PPL completeness) is reported separately.\n\n| check | result | detail | t(s) |\n|---|---|---|---|\n')
    for nme, ok, det, tt_ in RES:
        f.write(f'| {nme} | {"PASS" if ok else "FAIL"} | {det.replace("|","/")} | {tt_:.1f} |\n')
    f.write('\nNotes: B3/B4/B5 use int64 with explicit magnitude bounds (B1); the 9x9 rank certificates use float det of small integer h-rows with |det|>0.5 (Hadamard-bounded error << 0.5), exact Fraction fallback otherwise; max norm checked exactly on all vertices within 1e-9 relative of the float max. D enumeration is exact (rational Cholesky, integer ranges re-tested exactly), so nothing is missed.\n')
print('allok', allok, 'time', tot)
