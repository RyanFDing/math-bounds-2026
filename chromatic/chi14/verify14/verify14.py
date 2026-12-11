#!/usr/bin/env python3
"""verify14.py -- independent exact verifier for chi(R^14) <= 3720087 (run r12).

Written only from SPEC14.md, prestige-geo/chrom/FORMATS.md (part 2) and prestige-geo/chrom/SPEC.md.

usage: python3 verify14.py /path/to/claim14.json [--checks 0,1,2,3,4] [--vol both|own|normaliz]
                                                 [--partition K]

Checks
  0  claim file consistency (n, colours, tau2, U/Lw/cutoff vs dcert)
  1  lattice14.json (gram symmetric PD, K12 block, Schur complement, sub, |det sub|)
  2  K12 Delaunay certificate (Lemma B): every centre, distinctness mod K12, volume sum = 12!, deep centres in K12*
  3  diameter bound (Lemmas C, D): exact dist(c_l, K12*)^2, rational delta0_l, partition bound, U0 <= U, Lw > U, cutoff
  4  separation certificate (FORMATS part 2) incl. completeness by own enumeration of Gamma14 vectors

All decisions are exact (Python ints / Fractions, int64 with proven bounds, or determinants mod a prime with a
proven Hadamard bound |det| < p/2).  Floats are used only to enumerate candidate lattice points (Fincke-Pohst)
with a safety margin MARGIN on the squared norm; the float Cholesky error is bounded exactly at run time.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
os.environ.setdefault('NUMBA_NUM_THREADS', '1')

import sys
import json
import lzma
import math
import time
import argparse
from fractions import Fraction
from math import gcd, factorial

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kernels import fp_enum, batch_centres, det_mod, rank_mod, lift, PMOD  # noqa: E402
from voltri import placing_volume, find_volume_preserving_map  # noqa: E402

MARGIN = 1e-6
T0 = time.time()
RESULTS = []  # (name, status, detail)


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


def record(name, ok, detail=''):
    st = 'PASS' if ok is True else ('FAIL' if ok is False else str(ok))
    RESULTS.append((name, st, detail))
    log('%-58s %s  %s' % (name, st, detail))
    return ok


# ---------------------------------------------------------------- exact linear algebra (Fractions)
def F(s):
    if isinstance(s, (int, Fraction)):
        return Fraction(s)
    if isinstance(s, str):
        return Fraction(s.strip())
    raise TypeError('not an exact number: %r' % (s,))


def fmat(M):
    return [[F(x) for x in r] for r in M]


def det_exact(M):
    A = [list(map(Fraction, r)) for r in M]
    n = len(A)
    d = Fraction(1)
    for k in range(n):
        piv = next((r for r in range(k, n) if A[r][k] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            d = -d
        d *= A[k][k]
        for r in range(k + 1, n):
            if A[r][k] != 0:
                f = A[r][k] / A[k][k]
                for j in range(k, n):
                    A[r][j] -= f * A[k][j]
    return d


def inv_exact(M):
    n = len(M)
    A = [list(map(Fraction, r)) + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for k in range(n):
        piv = next((r for r in range(k, n) if A[r][k] != 0), None)
        if piv is None:
            raise ZeroDivisionError('singular')
        A[k], A[piv] = A[piv], A[k]
        p = A[k][k]
        A[k] = [x / p for x in A[k]]
        for r in range(n):
            if r != k and A[r][k] != 0:
                f = A[r][k]
                A[r] = [a - f * b for a, b in zip(A[r], A[k])]
    return [r[n:] for r in A]


def ldl_pivots(M):
    """Exact symmetric Gaussian elimination pivots (all > 0 <=> positive definite, Sylvester)."""
    A = [list(map(Fraction, r)) for r in M]
    n = len(A)
    piv = []
    for k in range(n):
        p = A[k][k]
        piv.append(p)
        if p <= 0:
            return piv
        for r in range(k + 1, n):
            f = A[r][k] / p
            if f:
                for j in range(k, n):
                    A[r][j] -= f * A[k][j]
    return piv


def is_pd(M):
    return all(p > 0 for p in ldl_pivots(M))


def matmul(A, B):
    return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]


def matvec(A, v):
    return [sum(a * b for a, b in zip(r, v)) for r in A]


def qf(G, x, y=None):
    y = x if y is None else y
    return sum(x[i] * sum(G[i][j] * y[j] for j in range(len(y))) for i in range(len(x)))


def lcm(a, b):
    return a // gcd(a, b) * b


def fsqrt_floor(x, digits=12):
    """Rational d with d >= 0 and d^2 <= x (x Fraction >= 0), close to sqrt(x)."""
    s = 10 ** digits
    v = x * s * s
    r = math.isqrt(v.numerator // v.denominator)
    d = Fraction(r, s)
    while d * d > x:
        d -= Fraction(1, s)
    assert d >= 0 and d * d <= x
    return d


def fsqrt_ceil(x, digits=12):
    s = 10 ** digits
    v = x * s * s
    r = math.isqrt(v.numerator // v.denominator) + 1
    d = Fraction(r, s)
    assert d * d >= x
    return d


# ---------------------------------------------------------------- rigorous float enumeration set-up
class Enumerator:
    """Fincke-Pohst for the exact rational Gram Gq.  Float Cholesky R with G~ = R^T R.
    Exact error bound: for real y, |y^T Gq y - y^T G~ y| <= ||Gq - G~||_F |y|^2 and |y|^2 <= y^T Gq y / lam_low,
    lam_low an exactly verified lower bound of the smallest eigenvalue of Gq.  We require this error (for
    the largest bound used) to be <= MARGIN/100; floating evaluation errors in the enumeration are of order
    1e-13 (values of size <= 100, < 50 flops each), far below MARGIN."""

    def __init__(self, Gq, name, Bmax):
        self.n = len(Gq)
        Gf = np.array([[float(x) for x in r] for r in Gq])
        L = np.linalg.cholesky(Gf)
        R = L.T.copy()
        self.q = np.diag(R) ** 2
        self.mu = R / np.diag(R)[:, None]
        # exact error of the float factorisation (floats are exact dyadic rationals)
        Rq = [[Fraction(float(x)) for x in r] for r in R]
        n = self.n
        E2 = Fraction(0)
        for i in range(n):
            for j in range(n):
                s = sum(Rq[k][i] * Rq[k][j] for k in range(n))
                E2 += (Gq[i][j] - s) ** 2
        lam = float(np.linalg.eigvalsh(Gf).min()) * 0.9
        lam_low = Fraction(lam).limit_denominator(10 ** 9)
        while not is_pd([[Gq[i][j] - (lam_low if i == j else 0) for j in range(n)] for i in range(n)]):
            lam_low /= 2
        self.lam_low = lam_low
        errF = math.sqrt(float(E2)) * 1.000001
        self.err = errF * float(F(Bmax) + 1) / float(lam_low)
        self.ok = self.err <= MARGIN / 100
        self.name = name
        log('  enumerator %s: ||G - R^T R||_F <= %.3g, lam_min >= %.4g, max induced error %.3g (margin %.0e) %s'
            % (name, errF, float(lam_low), self.err, MARGIN, 'OK' if self.ok else 'TOO LARGE'))

    def enum(self, z, B, cap=1 << 20):
        out = np.zeros((cap, self.n), np.int64)
        cnt = fp_enum(self.q, self.mu, np.asarray(z, float), float(B) + MARGIN, out, cap)
        if cnt > cap:
            raise RuntimeError('enumeration cap exceeded')
        return out[:cnt]


# ---------------------------------------------------------------- data loading
def load_json(path):
    with open(path) as f:
        return json.load(f)


def int_matrix(M, name):
    out = []
    for r in M:
        row = []
        for x in r:
            if isinstance(x, bool) or not isinstance(x, (int, str)):
                raise ValueError('%s: non-integer entry %r' % (name, x))
            if isinstance(x, str):
                fx = F(x)
                if fx.denominator != 1:
                    raise ValueError('%s: non-integer entry %r' % (name, x))
                x = int(fx)
            row.append(int(x))
        out.append(row)
    return out


# ================================================================ CHECK 0 / 1
def check_lattice(claim, lat, K12, ctx):
    n = lat.get('n')
    G = fmat(lat['gram'])
    ok_shape = n == 14 and len(G) == 14 and all(len(r) == 14 for r in G)
    record('1.0 lattice n = 14, gram 14x14', ok_shape)
    if not ok_shape:
        return False
    sym = all(G[i][j] == G[j][i] for i in range(14) for j in range(14))
    record('1.1 gram symmetric (exact)', sym)
    pd = is_pd(G)
    record('1.2 gram positive definite (exact LDL pivots > 0)', pd)
    G12k = fmat(K12['gram'])
    blk = all(G[i][j] == G12k[i][j] for i in range(12) for j in range(12)) and len(G12k) == 12
    record('1.3 leading 12x12 block == k12_holes gram', blk)
    G12 = [r[:12] for r in G[:12]]
    G12inv = inv_exact(G12)
    B = [[G[i][12 + l] for l in range(2)] for i in range(12)]          # 12 x 2
    BtGiB = matmul(matmul([list(c) for c in zip(*B)], G12inv), B)
    S = [[G[12 + a][12 + b] - BtGiB[a][b] for b in range(2)] for a in range(2)]
    tau2 = S[0][0]
    schur = (S[1][1] == tau2 and S[0][1] == -tau2 / 2 and S[1][0] == -tau2 / 2 and tau2 > 0)
    record('1.4 Schur complement = tau2[[1,-1/2],[-1/2,1]], tau2 > 0', schur, 'tau2 = %s' % tau2)
    tl = F(lat['tau2']) if 'tau2' in lat else None
    tc = F(claim['tau2']) if 'tau2' in claim else None
    record('1.5 tau2 equals lattice14.tau2 and claim14.tau2', tau2 == tl and tau2 == tc,
           'lattice %s claim %s' % (tl, tc))
    try:
        sub = int_matrix(lat['sub'], 'sub')
        subok = len(sub) == 14 and all(len(r) == 14 for r in sub)
    except Exception as e:
        sub, subok = None, False
        log('   ', e)
    record('1.6 sub: 14 integer rows of length 14', subok)
    if subok:
        dsub = abs(det_exact(sub))
        col = claim.get('colours')
        okc = dsub == 3720087 and dsub == col and dsub == lat.get('colours')
        record('1.7 |det sub| = colours = 3720087', okc,
               '|det sub| = %s, claim %s, lattice %s' % (dsub, col, lat.get('colours')))
    # horizontal offsets c_l (also compared with the file's c13, c14 if present)
    c13 = matvec(G12inv, [G[i][12] for i in range(12)])
    c14 = matvec(G12inv, [G[i][13] for i in range(12)])
    if 'c13' in lat and 'c14' in lat:
        same = [F(x) for x in lat['c13']] == c13 and [F(x) for x in lat['c14']] == c14
        record('1.8 (info) lattice14 c13, c14 equal G12^-1 G[0..11][l]', same)
    ctx.update(G=G, G12=G12, G12inv=G12inv, tau2=tau2, sub=sub, c13=c13, c14=c14)
    return sym and pd and blk and schur and subok


# ================================================================ CHECK 2 (Lemma B)
def load_type_centres(t, folder):
    if 'centres' in t:
        A = np.array(int_matrix(t['centres'], 'centres'), np.int64).reshape(-1, 12)
        return A
    fn = os.path.join(folder, t['centres_file'])
    if not os.path.exists(fn):
        return None
    op = lzma.open if fn.endswith('.xz') else open
    with op(fn, 'rt') as f:
        data = f.read()
    rows = [ln.split() for ln in data.splitlines() if ln.strip() and not ln.lstrip().startswith('#')]
    bad = [r for r in rows if len(r) != 12]
    if bad:
        raise ValueError('centres_file: line with %d fields' % len(bad[0]))
    A = np.array(rows, dtype=np.int64)
    return A


def k12_basic(K12, ctx):
    G = int_matrix(K12['gram'], 'k12 gram')
    ok = len(G) == 12 and all(len(r) == 12 for r in G) and all(G[i][j] == G[j][i] for i in range(12) for j in range(12))
    record('2.0 K12 gram 12x12 integral symmetric', ok)
    d = det_exact(G)
    record('2.1 det K12 gram = 729', d == 729, 'det = %s' % d)
    Gq = [[Fraction(x) for x in r] for r in G]
    pd = is_pd(Gq)
    if not (ok and pd):
        record('2.2 K12 gram positive definite', False)
        return None
    en = Enumerator(Gq, 'K12', 4)
    pts = en.enum(np.zeros(12), 4)
    norms = [qf(G, list(map(int, p))) for p in pts]
    nz = [x for x in norms if x != 0]
    mn = min(nz) if nz else None
    record('2.2 (sanity) K12 min norm = 4', mn == 4 and en.ok, 'min %s, #norm-4 vectors %d' % (mn, nz.count(4)))
    ctx['K12G'] = np.array(G, np.int64)
    ctx['K12Gq'] = Gq
    return en


def normaliz_volume(P):
    import PyNormaliz
    C = PyNormaliz.Cone(polytope=[[int(x) for x in p] for p in P])
    v = C.Volume()
    v = Fraction(v) if not isinstance(v, (list, tuple)) else Fraction(int(v[0]), int(v[1]))
    return v


def check_k12(K12, folder, ctx, args):
    en = k12_basic(K12, ctx)
    if en is None:
        return False
    G = ctx['K12G']
    types = K12['types']
    allok = True
    tinfo = []
    keys = []
    total_vol = 0
    general = []   # (type, index, centre, den, points) cells that are not 13-point simplices
    simplex_missing = False
    rmax = max(F(t['r2']) for t in types)
    # Hadamard bound in the G-metric: |det[x_1..x_12]| = vol(parallelotope)/sqrt(det G) <= prod |x_i|_G / 27.
    # Differences of two points on a sphere of radius^2 r2 have |x|^2 <= 4 r2, |e_j|_G = sqrt(G_jj).
    # => |simplex det| <= (4r2)^6/27; facet cofactors |c_j| <= (4r2)^(11/2) sqrt(G_jj)/27.  Both must be < p/2 so
    # that determinants computed mod p and lifted to (-p/2, p/2) are exact.
    hb = float((4 * rmax) ** 6 / 27)
    hc = float(4 * rmax) ** 5.5 * math.sqrt(max(G[j][j] for j in range(12))) / 27
    hb_ok = max(hb, hc) * 1.001 < PMOD // 2
    record('2.3 Hadamard bounds for modular determinants < p/2 (lifts exact)', hb_ok,
           'det bound %.4g, cofactor bound %.4g, p/2 = %d' % (hb, hc, PMOD // 2))
    if not hb_ok:
        return False
    for t in types:
        name = t.get('name')
        den = int(t['den'])
        r2 = F(t['r2'])
        A = load_type_centres(t, folder)
        if A is None:
            record('2.4 [%s] centres file %s present' % (name, t.get('centres_file')), 'NOT RUN',
                   'file missing')
            simplex_missing = True
            allok = False
            tinfo.append((name, r2, den, None))
            continue
        N = len(A)
        log('  type %s: %d centres, r2 = %s, den = %d' % (name, N, r2, den))
        maxpts = 128
        chunk = 20000
        NPall = np.zeros(N, np.int64)
        BADall = np.zeros(N, np.int64)
        DETall = np.zeros(N, np.int64)
        NCall = np.zeros(N, np.int64)
        en_t = Enumerator(ctx['K12Gq'], 'K12 (r2=%s)' % r2, r2)
        allok &= en_t.ok
        t1 = time.time()
        for s in range(0, N, chunk):
            Ac = np.ascontiguousarray(A[s:s + chunk])
            n_c = len(Ac)
            PTS = np.zeros((n_c, maxpts, 12), np.int64)
            NP = np.zeros(n_c, np.int64)
            BAD = np.zeros(n_c, np.int64)
            DET = np.zeros(n_c, np.int64)
            NC = np.zeros(n_c, np.int64)
            batch_centres(en_t.q, en_t.mu, G, Ac, den, r2.numerator, r2.denominator, MARGIN, maxpts,
                          PTS, NP, BAD, DET, NC)
            NPall[s:s + n_c] = NP
            BADall[s:s + n_c] = BAD
            DETall[s:s + n_c] = DET
            NCall[s:s + n_c] = NC
            for k in np.nonzero(NP != 13)[0]:
                if NP[k] > maxpts:
                    BADall[s + k] = 3
                elif NP[k] >= 13:
                    general.append((name, s + k, Ac[k].copy(), den, PTS[k, :NP[k]].copy()))
            if N > chunk:
                log('    %s: %d / %d centres done (%.1fs)' % (name, min(s + chunk, N), N, time.time() - t1))
        nb = int((BADall != 0).sum())
        record('2.4 [%s] no lattice point strictly inside any sphere (i)' % name, nb == 0,
               '%d centres, %d violations (first: %s)' % (N, nb, (np.nonzero(BADall)[0][:5]).tolist()))
        allok &= nb == 0
        simp = NPall == 13
        degen = simp & (DETall == 0)
        few = NPall < 13
        spanned = (simp & (DETall != 0)).sum()
        # general cells: affine span checked below via exact rank
        record('2.5 [%s] point counts at r2' % name, True,
               'distribution %s' % dict(zip(*[x.tolist() for x in np.unique(NPall, return_counts=True)])))
        bad_span = int(degen.sum() + few.sum())
        if bad_span:
            record('2.5b [%s] cells with < 13 points or zero simplex det (do not span)' % name, False,
                   '%d' % bad_span)
            allok = False
        total_vol += int(np.abs(DETall[simp]).sum())
        tinfo.append((name, r2, den, A))
        log('    simplex-type volume so far %d (%d 13-point cells, %.1fs)' % (total_vol, spanned, time.time() - t1))
        # dual-lattice membership info: G a == 0 mod den
        inK = np.all((A @ G.T) % den == 0, axis=1)
        ctx.setdefault('dual_flags', {})[name] = inK
    # general cells (deep / shallow / any non-simplex) -- spanning + volume by two methods
    gvol, gok = general_volumes(general, ctx, args)
    allok &= gok
    total_vol += gvol
    # distinctness modulo K12 across all types
    present = [(nm, r2, den, A) for (nm, r2, den, A) in tinfo if A is not None]
    Dc = 1
    for _, _, den, _ in present:
        Dc = lcm(Dc, den)
    if present:
        keys = np.concatenate([((A * (Dc // den)) % Dc).astype(np.int64) for (_, _, den, A) in present])
        u = np.unique(keys, axis=0)
        dup = len(keys) - len(u)
        st = False if dup else ('NOT RUN' if simplex_missing else True)
        record('2.7 centres pairwise distinct modulo K12 (all listed types)', st,
               '%d centres, %d duplicates%s' % (len(keys), dup, ' (partial: a centres file is missing)' if simplex_missing else ''))
        allok &= dup == 0
    # volume identity
    if simplex_missing:
        record('2.8 sum of normalised volumes = 12! = 479001600', 'NOT RUN',
               'partial sum without missing file = %d' % total_vol)
    else:
        record('2.8 sum of normalised volumes = 12! = 479001600', total_vol == factorial(12),
               'sum = %d (12! - sum = %d)' % (total_vol, factorial(12) - total_vol))
        allok &= total_vol == factorial(12)
    # radii
    r2s = [r2 for (_, r2, _, _) in tinfo]
    Rd2 = max(r2s)
    deep = [nm for (nm, r2, _, _) in tinfo if r2 == Rd2]
    others = [r2 for (nm, r2, _, _) in tinfo if r2 != Rd2]
    Rs2 = max(others) if others else Fraction(0)
    ctx['Rd2'], ctx['Rs2'] = Rd2, Rs2
    log('  Rd2 = %s (types %s), Rs2 = %s' % (Rd2, deep, Rs2))
    dualok = True
    for nm in deep:
        fl = ctx.get('dual_flags', {}).get(nm)
        if fl is None:
            dualok = False
            continue
        if not fl.all():
            dualok = False
            log('    deep centres not in K12*: %s' % np.nonzero(~fl)[0][:10].tolist())
    record('2.9 every deep centre (r2 = Rd2 = %s) lies in K12* (G12 z integral)' % Rd2, dualok)
    allok &= dualok
    if any(r[0].startswith('2.') and r[1] == 'FAIL' for r in RESULTS):
        return False
    if simplex_missing:
        return 'NOT RUN'
    return bool(allok)


def general_volumes(general, ctx, args):
    """Cells that are not 13-point simplices: exact affine span, volume by PyNormaliz and by own code."""
    if not general:
        return 0, True
    G = ctx['K12G']
    ok = True
    total = 0
    t1 = time.time()
    # exact span (rank mod p is a lower bound of the rational rank)
    nspan = 0
    for (nm, k, a, den, P) in general:
        if rank_mod(P[1:] - P[0]) == 12:
            nspan += 1
    record('2.5c non-simplex cells affinely span R^12 (ii)', nspan == len(general),
           '%d of %d' % (nspan, len(general)))
    ok &= nspan == len(general)
    # own method: placing triangulation, with reduction by explicit volume-preserving affine bijections
    own = [None] * len(general)
    refs = []  # (points, volume)
    nmap = ntri = 0
    if args.vol in ('both', 'own'):
        for idx, (nm, k, a, den, P) in enumerate(general):
            v = None
            for (RP, Rv) in refs:
                if len(RP) == len(P) and find_volume_preserving_map(RP, P, G):
                    v = Rv
                    nmap += 1
                    break
            if v is None:
                vol, nsimp, vz = placing_volume(P, (a, den))
                cone = Fraction(vz[0], vz[1])
                if cone != vol:
                    log('    own volume mismatch (placing %s vs cone-from-z %s) cell %s#%d' % (vol, cone, nm, k))
                    ok = False
                v = vol
                ntri += 1
                refs.append((P, v))
                log('    own triangulation %s#%d: %d points, vol %d, %d simplices (cone check %s)'
                    % (nm, k, len(P), vol, nsimp, cone))
            own[idx] = v
        log('  own volumes: %d triangulations, %d cells via verified affine |det|=1 bijections (%.1fs)'
            % (ntri, nmap, time.time() - t1))
    nz = [None] * len(general)
    if args.vol in ('both', 'normaliz'):
        t2 = time.time()
        for idx, (nm, k, a, den, P) in enumerate(general):
            nz[idx] = normaliz_volume(P)
            if idx % 50 == 49:
                log('    normaliz %d / %d (%.1fs)' % (idx + 1, len(general), time.time() - t2))
        log('  normaliz volumes done (%.1fs)' % (time.time() - t2))
    agree = True
    by = {}
    for idx, (nm, k, a, den, P) in enumerate(general):
        vals = [x for x in (own[idx], nz[idx]) if x is not None]
        if len(set(vals)) != 1:
            agree = False
            log('    volume disagreement %s#%d: own %s normaliz %s' % (nm, k, own[idx], nz[idx]))
        v = vals[0]
        total += int(v)
        by.setdefault((nm, len(P), int(v)), 0)
        by[(nm, len(P), int(v))] += 1
    record('2.6 non-simplex cell volumes (%s) agree' % args.vol, agree,
           '; '.join('%s: %d cells x %d pts x vol %d' % (nm, c, npt, v) for (nm, npt, v), c in sorted(by.items())))
    ok &= agree
    return total, ok


# ================================================================ CHECK 3 (Lemmas C, D)
def phi(A, B, tau2):
    if B - A + tau2 < 0:
        return A
    if B - A - tau2 > 0:
        return B
    return A + (B - A + tau2) ** 2 / (4 * tau2)


def check_diameter(ctx, dcert, args):
    G12 = ctx['G12']
    G12inv = ctx['G12inv']
    tau2 = ctx['tau2']
    Rd2, Rs2 = ctx['Rd2'], ctx['Rs2']
    G = ctx['G']
    cl = {
        'b13': ctx['c13'],
        'b14': ctx['c14'],
        'b13+b14': matvec(G12inv, [G[i][12] + G[i][13] for i in range(12)]),
    }
    ok = True
    s = [a + b for a, b in zip(ctx['c13'], ctx['c14'])]
    record('3.0 c_(b13+b14) = c13 + c14 (exact)', s == cl['b13+b14'])
    # dual lattice K12* in K12 coordinates = G12^{-1} Z^12; dist^2(c, G^{-1} m) = (Gc - m)^T G^{-1} (Gc - m)
    en = None

    def g(r2_):  # g as a function of r^2
        return max(Rd2 - r2_, Rs2)

    K = args.partition
    bnds = {}
    for nm, c in cl.items():
        t = matvec(G12, c)  # exact target
        m0 = [round(x) for x in t]
        y0 = [ti - mi for ti, mi in zip(t, m0)]
        Q0 = qf(G12inv, y0)
        if en is None:
            # Babai bounds of all three directions first, so the error bound covers the largest radius used
            Qmax = 0
            for c2 in cl.values():
                t2 = matvec(G12, c2)
                Qmax = max(Qmax, qf(G12inv, [ti - round(ti) for ti in t2]))
            en = Enumerator(G12inv, 'K12* (Gram G12^-1)', Qmax)
            ok &= en.ok
        cands = en.enum([float(x) for x in t], Q0)
        best = None
        for m in cands:
            y = [ti - int(mi) for ti, mi in zip(t, m)]
            v = qf(G12inv, y)
            if best is None or v < best:
                best = v
        assert best is not None and best <= Q0
        d2 = best
        delta0 = fsqrt_floor(d2, 9)
        assert delta0 * delta0 <= d2
        # partition bound: r1 in [0, delta0], a_k = k delta0 / K
        a = [delta0 * k / K for k in range(K + 1)]
        bnd = max(phi(g(a[k] ** 2), g((delta0 - a[k + 1]) ** 2), tau2) for k in range(K))
        bnds[nm] = bnd
        log('  %-8s dist(c,K12*)^2 = %s (~%.6f), %d candidates; delta0 = %s; Bnd <= %s (~%.6f)'
            % (nm, d2, float(d2), len(cands), delta0, bnd, float(bnd)))
    U0 = 4 * (max(bnds.values()) + tau2 / 12)
    U = F(dcert['U'])
    Lw = F(dcert['Lw'])
    cutoff = F(dcert['cutoff'])
    record('3.1 U0 = 4(max_l Bnd + tau2/12) <= dcert U', U0 <= U,
           'U0 = %s ~ %.6f, U = %s' % (U0, float(U0), U))
    ok &= U0 <= U
    record('3.2 Lw > U', Lw > U, 'Lw = %s' % Lw)
    ok &= Lw > U
    cut = cutoff >= Lw + U and (cutoff - Lw - U) ** 2 >= 4 * Lw * U
    record('3.3 cutoff >= (sqrt Lw + sqrt U)^2 (exact)', cut,
           'cutoff %s, (sqrtLw+sqrtU)^2 ~ %.6f' % (cutoff, (math.sqrt(Lw) + math.sqrt(U)) ** 2))
    ok &= cut
    ctx['U0'] = U0
    return bool(ok)


# ================================================================ CHECK 4 (separation, FORMATS part 2)
def check_separation(ctx, dcert, claim):
    G = ctx['G']
    sub = ctx['sub']
    ok = True
    n_ok = dcert.get('n') == 14
    gr = fmat(dcert['gram']) == G
    try:
        dsub = int_matrix(dcert['sub'], 'dcert sub')
    except Exception:
        dsub = None
    sb = dsub == sub
    record('4.0 dcert n = 14, gram == lattice gram, sub == lattice sub', n_ok and gr and sb,
           'n %s gram %s sub %s' % (n_ok, gr, sb))
    ok &= n_ok and gr and sb
    idx = abs(det_exact(sub))
    record('4.1 dcert index = |det sub|', dcert.get('index') == idx, 'index %s' % dcert.get('index'))
    ok &= dcert.get('index') == idx
    U, Lw, cutoff = F(dcert['U']), F(dcert['Lw']), F(dcert['cutoff'])
    # integer scaling
    D = 1
    for r in G:
        for x in r:
            D = lcm(D, x.denominator)
    Gi = [[int(x * D) for x in r] for r in G]
    Gi_np = np.array(Gi, dtype=object)
    subinv = inv_exact(sub)
    certified = set()
    nbad = 0
    reasons = {}
    t1 = time.time()
    for ci, c in enumerate(dcert['certs']):
        why = None
        try:
            v = [int(x) for x in c['v']]
            if len(v) != 14 or any(not isinstance(x, int) for x in c['v']):
                why = 'v malformed'
            elif all(x == 0 for x in v):
                why = 'v = 0'
            else:
                k = [sum(Fraction(v[i]) * subinv[i][j] for i in range(14)) for j in range(14)]
                if any(x.denominator != 1 for x in k):
                    why = 'v not in Gamma'
            if why is None:
                mus = []
                for h, m in c['mu']:
                    if len(h) != 14 or any(isinstance(x, bool) or not isinstance(x, int) for x in h):
                        why = 'h not an integer vector'
                        break
                    mu = F(m)
                    if mu < 0:
                        why = 'mu < 0'
                        break
                    mus.append((h, mu))
                if why is None and not mus:
                    why = 'empty mu'
            if why is None:
                Lc = 1
                for _, mu in mus:
                    Lc = lcm(Lc, mu.denominator)
                W = [0] * 14
                S2 = 0
                for h, mu in mus:
                    mm = int(mu * Lc)
                    for i in range(14):
                        W[i] += mm * h[i]
                    S2 += mm * int(qf(Gi, h))
                Gv = [sum(Gi[i][j] * v[j] for j in range(14)) for i in range(14)]
                T = sum(W[i] * Gv[i] for i in range(14)) - S2       # = 2 t L D
                WW = qf(Gi, W)                                       # = L^2 D w.w
                if not T > 0:
                    why = 't <= 0'
                elif not Lw.denominator * T * T >= Lw.numerator * D * WW:
                    why = '(2t)^2 < Lw w.w'
        except Exception as e:  # malformed
            why = 'malformed: %s' % e
        if why is None:
            certified.add(tuple(v))
        else:
            nbad += 1
            reasons[why] = reasons.get(why, 0) + 1
    record('4.2 every certificate valid (mu>=0, h integral, v in Gamma\\{0}, t>0, (2t)^2>=Lw w.w)', nbad == 0,
           '%d certs, %d invalid %s (%.1fs)' % (len(dcert['certs']), nbad, reasons or '', time.time() - t1))
    ok &= nbad == 0
    # completeness: enumerate all nonzero v in Gamma with v.v < cutoff
    SG = matmul(matmul([list(map(Fraction, r)) for r in sub], G), [list(map(Fraction, c)) for c in zip(*sub)])
    en = Enumerator(SG, 'Gamma14', cutoff)
    ok &= en.ok
    cands = en.enum(np.zeros(14), cutoff)
    sub_np = np.array(sub, dtype=np.int64)
    V = cands @ sub_np  # rows: L14 coordinates
    nvec = 0
    missing = []
    for v in V:
        vv = [int(x) for x in v]
        if all(x == 0 for x in vv):
            continue
        nv = Fraction(qf(Gi, vv), D)
        if nv >= cutoff:
            continue
        nvec += 1
        if tuple(vv) not in certified and tuple(-x for x in vv) not in certified:
            missing.append(vv)
    record('4.3 completeness: certificate for v or -v for all nonzero v in Gamma, v.v < cutoff', not missing,
           '%d vectors enumerated (%d up to sign), %d missing%s' % (nvec, nvec // 2, len(missing),
                                                                  (' e.g. %s' % missing[0]) if missing else ''))
    ok &= not missing
    return bool(ok)


# ================================================================ main
def guarded(num, fn, *a):
    try:
        return fn(*a)
    except Exception as e:  # malformed / inconsistent data must not crash the verifier silently
        import traceback
        traceback.print_exc()
        record('%d.X check %d raised %s' % (num, num, type(e).__name__), False, str(e)[:200])
        return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('claim')
    ap.add_argument('--checks', default='0,1,2,3,4')
    ap.add_argument('--vol', default='both', choices=['both', 'own', 'normaliz'])
    ap.add_argument('--partition', type=int, default=4000)
    args = ap.parse_args()
    checks = set(int(x) for x in args.checks.split(','))
    folder = os.path.dirname(os.path.abspath(args.claim))
    log('verify14: claim = %s, checks = %s, vol = %s' % (os.path.abspath(args.claim), sorted(checks), args.vol))
    claim = load_json(args.claim)
    lat = load_json(os.path.join(folder, claim['lattice']))
    dcert = load_json(os.path.join(folder, claim['dcert']))
    K12 = load_json(os.path.join(folder, claim['k12_holes']))
    ctx = {}
    status = {}
    if 0 in checks:
        ok = claim.get('n') == 14 and claim.get('colours') == 3720087
        okU = all(k not in claim or F(claim[k2]) == F(dcert[k]) for k, k2 in (('U', 'U_used'), ('Lw', 'Lw'), ('cutoff', 'cutoff')))
        record('0.0 claim14: n = 14, colours = 3720087, U_used/Lw/cutoff = dcert values', ok and okU)
        status[0] = ok and okU
    status[1] = guarded(1, check_lattice, claim, lat, K12, ctx)   # always needed for later checks
    if 2 in checks:
        status[2] = guarded(2, check_k12, K12, folder, ctx, args)
    else:
        types = K12['types']
        r2s = [F(t['r2']) for t in types]
        ctx['Rd2'] = max(r2s)
        ctx['Rs2'] = max([r for r in r2s if r != ctx['Rd2']] or [0])
        log('  (check 2 skipped: using declared Rd2 = %s, Rs2 = %s)' % (ctx['Rd2'], ctx['Rs2']))
    if 3 in checks:
        status[3] = guarded(3, check_diameter, ctx, dcert, args)
    if 4 in checks:
        status[4] = guarded(4, check_separation, ctx, dcert, claim)
    print()
    print('=' * 100)
    names = {0: 'claim file', 1: 'lattice14 (Gram, Schur complement, sub, colours)',
             2: 'K12 Delaunay certificate (Lemma B)', 3: 'diameter bound (Lemmas C, D)',
             4: 'separation certificate (FORMATS part 2)'}
    for k in sorted(status):
        if k == 1 and 1 not in checks:
            continue
        v = status[k]
        print('CHECK %d %-50s %s' % (k, names[k], 'PASS' if v is True else ('NOT RUN' if v == 'NOT RUN' else 'FAIL')))
    fails = [r for r in RESULTS if r[1] == 'FAIL']
    notrun = [r for r in RESULTS if r[1] == 'NOT RUN']
    if fails:
        overall = 'FAIL'
    elif notrun or checks != {0, 1, 2, 3, 4}:
        overall = 'INCOMPLETE (no failures; some checks not run)'
    else:
        overall = 'PASS'
    if fails:
        print('failed sub-checks:')
        for r in fails:
            print('   ', r[0], '--', r[2])
    print('OVERALL: %s   (%.1fs)' % (overall, time.time() - T0))
    if overall == 'PASS':
        print('=> chi(R^14) <= 3720087 verified (given Lemmas A-D of SPEC14.md / SPEC.md)')
    return 0 if overall == 'PASS' else (1 if fails else 2)


if __name__ == '__main__':
    sys.exit(main())
