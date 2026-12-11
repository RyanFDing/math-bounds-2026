"""review3/sep: own exact checks of the separation step and colour count for chi(R^11) <= 115248.
Reads only: d11/lattice_115248.json, d11/dcert_115248.json, lattice_28812.json."""
import sys, time, json
from fractions import Fraction as F
import flint
from exactlib import *

t_start = time.time()
RES = {}


def log(*a):
    print(*a, flush=True)


L11 = load('d11/lattice_115248.json')
DC = load('d11/dcert_115248.json')
B10 = load('lattice_28812.json')
G11 = gram_of(L11['gram'])
G10 = gram_of(B10['gram'])
S11 = [[int(x) for x in r] for r in L11['sub']]
S10 = [[int(x) for x in r] for r in B10['sub']]
n = 11
assert len(G11) == 11 and all(len(r) == 11 for r in G11)

# ---------------- check 1 ----------------
sym = all(G11[i][j] == G11[j][i] for i in range(n) for j in range(n))
mins = leading_minors(G11)
pd = all(m > 0 for m in mins)
_, Bn11 = gso(G11)
pd2 = all(b > 0 for b in Bn11)
block = all(G11[i][j] == G10[i][j] for i in range(10) for j in range(10)) and len(G10) == 10
g = [G11[i][10] for i in range(10)]
q = G11[10][10]
c = solve(G10, g)
t2 = q - sum(g[i] * c[i] for i in range(10))
sym10 = all(G10[i][j] == G10[j][i] for i in range(10) for j in range(10))
pd10 = all(m > 0 for m in leading_minors(G10))
detG11 = mins[-1]
detG10 = det_frac(G10)
log('CHECK1 symmetric', sym, 'PD(minors)', pd, 'PD(LDL)', pd2, 'G10 sym/PD', sym10, pd10, 'leading block == G10', block)
log('  det G11 =', detG11, ' det G10 =', detG10, ' ratio =', detG11 / detG10)
log('  t2 =', t2, ' c =', [str(x) for x in c])
log('  file t2 =', L11.get('t2'), ' file c =', L11.get('c_L10coords'))
RES['check1'] = dict(sym=sym, pd=pd and pd2, block=block, t2=str(t2), detG11=str(detG11), detG10=str(detG10),
                     t2_eq_19_40=(t2 == F(19, 40)), c=[str(x) for x in c],
                     c_matches_file=[str(x) for x in c] == [str(F(x)) for x in L11.get('c_L10coords', [])])

# ---------------- check 2 ----------------
gram_same = [[F(x) for x in r] for r in DC['gram']] == G11
gram_str_same = DC['gram'] == L11['gram']
sub_same = [[int(x) for x in r] for r in DC['sub']] == S11
detS11 = det_frac(S11)
detS10 = det_frac(S10)
rank11 = detS11 != 0
int_rows = all(isinstance(x, int) for r in DC['sub'] for x in r) and all(isinstance(x, int) for r in L11['sub'] for x in r)
# also flint det
fdet = flint.fmpz_mat(S11).det()
log('CHECK2 dcert gram==lattice gram', gram_same, '(string-identical', gram_str_same, ') sub identical', sub_same,
    'integer rows', int_rows)
log('  det sub11 =', detS11, ' flint det =', fdet, ' det sub10 =', detS10, ' 4*28812 =', 4 * 28812,
    ' dcert index =', DC['index'], ' lattice index =', L11['index'])
padded = all(S11[i][:10] == S10[i] and S11[i][10] == 0 for i in range(10)) and S11[10] == [0] * 10 + [4]
log('  sub11 = (sub10 padded with 0) + (0,..,0,4):', padded)
RES['check2'] = dict(gram_same=gram_same, sub_same=sub_same, detS11=str(detS11), detS10=str(detS10), rank11=rank11,
                     int_rows=int_rows, padded_structure=padded,
                     ok=gram_same and sub_same and abs(detS11) == 115248 and abs(detS10) == 28812
                     and int(DC['index']) == 115248)

# ---------------- check 3 ----------------
U = F(DC['U']); Lw = F(DC['Lw']); cutoff = F(DC['cutoff'])
c3a = Lw > U
c3b = cutoff >= Lw + U
c3c = (cutoff - Lw - U) ** 2 >= 4 * Lw * U
log('CHECK3 U =', U, 'Lw =', Lw, 'cutoff =', cutoff)
log('  Lw - U =', Lw - U, '; cutoff-Lw-U =', cutoff - Lw - U, '; (cutoff-Lw-U)^2 - 4LwU =',
    (cutoff - Lw - U) ** 2 - 4 * Lw * U, '=', float((cutoff - Lw - U) ** 2 - 4 * Lw * U))
log('  results', c3a, c3b, c3c, '; (sqrtLw+sqrtU)^2 ~', float(Lw + U + 2 * (Lw * U) ** 0.5))
# smallest admissible integer cutoff
mincut = next(k for k in range(1, 100) if k >= Lw + U and (k - Lw - U) ** 2 >= 4 * Lw * U)
log('  smallest integer cutoff allowed:', mincut)
RES['check3'] = dict(U=str(U), Lw=str(Lw), cutoff=str(cutoff), Lw_gt_U=c3a, cut_ge_sum=c3b, cut_sq=c3c,
                     margin_Lw_U=str(Lw - U), margin_sq=str((cutoff - Lw - U) ** 2 - 4 * Lw * U),
                     approx_sqrt_bound=float(Lw + U + 2 * (Lw * U) ** 0.5), min_int_cutoff=mincut)

# ---------------- check 4: enumeration ----------------
Gs = congruence([[F(x) for x in r] for r in S11], G11)  # Gram of sublattice basis
# method A: own exact LLL + own exact Fincke-Pohst
t0 = time.time()
TA, GA = lll_gram(Gs, delta=F(99, 100))
assert congruence([[F(x) for x in r] for r in TA], Gs) == GA
assert abs(det_frac(TA)) == 1
_, BnA = gso(GA)
log('CHECK4A own LLL done in %.1fs; reduced diag:' % (time.time() - t0), [float(GA[i][i]) for i in range(n)])
zsA, nodesA = enum_fp(GA, cutoff)
# z in reduced coords -> sublattice coords -> L11 coords
BA = [vecmat(TA[i], S11) for i in range(n)]  # reduced basis rows in L11 coords


def collect(zs, Brows, label):
    vs = {}
    for z in zs:
        if not any(z):
            continue
        v = vecmat(z, Brows)
        nv = ip(v, G11, v)  # exact norm recomputed in L11 coords
        if nv < cutoff:
            vs[tuple(v)] = nv
    log('  %s: %d nonzero vectors with v.v < cutoff (strict)' % (label, len(vs)))
    return vs


VA = collect(zsA, BA, 'method A (own LLL delta=99/100 + exact FP, %d nodes, %.1fs)' % (nodesA, time.time() - t0))
eqcut = sum(1 for z in zsA if any(z) and ip(vecmat(z, BA), G11, vecmat(z, BA)) == cutoff)
log('  vectors with v.v == cutoff exactly (need no cert):', eqcut)

# method B: flint LLL in Gram representation on the scaled integer Gram, exact transform; FP with basis in reversed order
t0 = time.time()
den = 1
for r in Gs:
    for x in r:
        den = den * x.denominator // __import__('math').gcd(den, x.denominator)
Gint = [[int(x * den) for x in r] for r in Gs]
Lred, TB = flint.fmpz_mat(Gint).lll(transform=True, rep='gram', gram='exact', delta=0.75, eta=0.51)
TB = [[int(TB[i, j]) for j in range(n)] for i in range(n)]
assert abs(det_frac(TB)) == 1
TB = TB[::-1]  # reverse order: a different enumeration tree
GB = congruence([[F(x) for x in r] for r in TB], Gs)
assert sorted(GB[i][i] for i in range(n)) == sorted(F(int(Lred[i, i]), den) for i in range(n))
zsB, nodesB = enum_fp(GB, cutoff)
BB = [vecmat(TB[i], S11) for i in range(n)]
VB = collect(zsB, BB, 'method B (flint gram-LLL delta=0.75, reversed order, exact FP, %d nodes, %.1fs)' % (nodesB, time.time() - t0))

# method C: layer decomposition, no reduction of G11 at all.
# v in G11  <=>  v = (u, 4k), u in G10 (base sub rows), and v.v = |u + 4k c|^2_{G10} + 16 k^2 t2.
t0 = time.time()
G10s = congruence([[F(x) for x in r] for r in S10], G10)
S10inv = inverse([[F(x) for x in r] for r in S10])
VC = {}
nodesC = 0
kmax = 0
while 16 * (kmax + 1) ** 2 * t2 < cutoff:
    kmax += 1
log('  method C: layers |k| <=', kmax, '(16 k^2 t2 for k=kmax+1:', 16 * (kmax + 1) ** 2 * t2, ')')
for k in range(-kmax, kmax + 1):
    shift = [4 * k * x for x in c]          # L10 coords
    y = vecmat(shift, S10inv)               # in sub10 coords: shift = y^T S10
    R = cutoff - 16 * k * k * t2
    zs, nd = enum_fp(G10s, R, y)            # NB: no LLL here, the raw base sub basis
    nodesC += nd
    for z in zs:
        u = vecmat(z, S10)
        v = list(u) + [4 * k]
        if not any(v):
            continue
        nv = ip(v, G11, v)
        if nv < cutoff:
            VC[tuple(v)] = nv
log('  method C (layers, unreduced base sub, exact FP with centre, %d nodes, %.1fs): %d vectors' % (nodesC, time.time() - t0, len(VC)))
agree = set(VA) == set(VB) == set(VC)
log('  A == B == C:', agree)
norms = sorted(set(VA.values()))
minnorm = norms[0]
shortest = [v for v, x in VA.items() if x == minnorm]
layer_counts = {}
for v in VA:
    layer_counts[v[10] // 4] = layer_counts.get(v[10] // 4, 0) + 1
log('  layer counts (k: count):', dict(sorted(layer_counts.items())))
log('  CHECK6a shortest nonzero sublattice norm =', minnorm, '~', float(minnorm), 'count', len(shortest), 'e.g.', shortest[0])
log('  distinct norms (first 10):', [str(x) for x in norms[:10]], ' max norm < cutoff:', norms[-1])
RES['check4'] = dict(countA=len(VA), countB=len(VB), countC=len(VC), agree=agree, nodesA=nodesA, nodesB=nodesB,
                     nodesC=nodesC, eq_cutoff=eqcut, layer_counts={str(k): v for k, v in layer_counts.items()},
                     max_norm_below_cutoff=str(norms[-1]))
RES['check6a'] = dict(min_norm=str(minnorm), count=len(shortest), example=list(shortest[0]))

# ---------------- check 5: certificates ----------------
S11F = [[F(x) for x in r] for r in S11]
S11inv = inverse(S11F)


def check_cert(cert, Lw):
    """returns (ok, reason, bound=(2s)^2/(w.w))"""
    v = cert['v']
    if len(v) != n or not all(isinstance(x, int) for x in v):
        return False, 'v not integer 11-vector', None
    w = [F(0)] * n
    beta = F(0)
    for h, m in cert['mu']:
        if len(h) != n or not all(isinstance(x, int) for x in h):
            return False, 'h not integer 11-vector', None
        m = F(m)
        if m < 0:
            return False, 'negative mu', None
        for i in range(n):
            w[i] += m * h[i]
        beta += m * ip(h, G11, h) / 2
    s = ip(w, G11, [F(x, 2) for x in v]) - beta
    ww = ip(w, G11, w)
    if not s > 0:
        return False, 's <= 0', None
    if ww == 0:
        return False, 'w = 0', None
    bound = (2 * s) ** 2 / ww
    if not (2 * s) ** 2 >= Lw * ww:
        return False, '(2s)^2 < Lw w.w', bound
    return True, 'ok', bound


def in_sub(v):
    z = vecmat([F(x) for x in v], S11inv)
    return all(x.denominator == 1 for x in z), z


def full_check(certs, cutoff, Lw, U, label):
    """complete separation-step verdict for given data; returns (ok, info)"""
    info = {}
    ok = Lw > U and cutoff >= Lw + U and (cutoff - Lw - U) ** 2 >= 4 * Lw * U
    info['constants_ok'] = ok
    if cutoff == F(DC['cutoff']):
        need = set(canon(list(v)) for v in VA)
    else:
        # re-enumerate for a different cutoff (own LLL basis, exact FP)
        zs, _ = enum_fp(GA, cutoff)
        need = set()
        for z in zs:
            if any(z):
                v = vecmat(z, BA)
                if ip(v, G11, v) < cutoff:
                    need.add(canon(v))
    have = {}
    bad = []
    notsub = []
    minb = None
    for ci, cert in enumerate(certs):
        good, why, b = check_cert(cert, Lw)
        if not good:
            bad.append((ci, why))
        else:
            minb = b if minb is None or b < minb else minb
        isin, _ = in_sub(cert['v'])
        if not isin:
            notsub.append(ci)
        have[canon(cert['v'])] = good and isin
    missing = [v for v in need if not have.get(v, False)]
    extra = [v for v in have if v not in need]
    ok = ok and not bad and not notsub and not missing
    info.update(need=len(need), certs=len(certs), bad=bad[:5], nbad=len(bad), notsub=notsub, missing=len(missing),
                extra_not_enumerated=len(extra), min_bound=minb)
    log('  [%s] ok=%s need=%d certs=%d bad=%d notsub=%d missing=%d extra=%d min_bound=%s' %
        (label, ok, len(need), len(certs), len(bad), len(notsub), len(missing), len(extra),
         None if minb is None else '%s ~ %.6f' % (minb, float(minb))))
    return ok, info


log('CHECK5 certificates')
certs = DC['certs']
canon_certs = [canon(cc['v']) for cc in certs]
dup = len(canon_certs) - len(set(canon_certs))
cert_norms_lt = all(ip(cc['v'], G11, cc['v']) < cutoff for cc in certs)
nh = [len(cc['mu']) for cc in certs]
ok5, info5 = full_check(certs, cutoff, Lw, U, 'real data')
bounds = []
for cc in certs:
    _, _, b = check_cert(cc, Lw)
    bounds.append((b, cc['v']))
bounds.sort()
log('  duplicates (up to sign):', dup, '; all cert v have norm < cutoff:', cert_norms_lt,
    '; #h per cert min/max:', min(nh), max(nh))
log('  5 smallest certified bounds:', [(str(b), float(b), v, str(ip(v, G11, v))) for b, v in bounds[:5]])
nmin = sum(1 for b, v in bounds if b == bounds[0][0])
log('  number of certs attaining the min bound:', nmin)
horiz = [(b, v) for b, v in bounds if v[10] == 0]
log('  horizontal (k=0) certs:', len(horiz), ' min bound among them', horiz[0][0] if horiz else None)
RES['check5'] = dict(ok=ok5, duplicates=dup, cert_norms_lt_cutoff=cert_norms_lt,
                     **{k: (str(v) if isinstance(v, F) else v) for k, v in info5.items()},
                     min_bound_float=float(bounds[0][0]), n_attaining_min=nmin,
                     smallest5=[(str(b), v) for b, v in bounds[:5]])

# ---------------- check 6c: negative controls ----------------
log('CHECK6c negative controls')
neg = {}
# drop one certificate
okd, _ = full_check(certs[1:], cutoff, Lw, U, 'drop cert 0')
neg['drop_cert0'] = okd
# perturb one mu: the tightest certificate, scale its first mu by 1/2
import copy
tight_idx = min(range(len(certs)), key=lambda i: check_cert(certs[i], Lw)[2])
pc = copy.deepcopy(certs)
h0, m0 = pc[tight_idx]['mu'][0]
pc[tight_idx]['mu'][0] = [h0, str(F(m0) / 2)]
okp, _ = full_check(pc, cutoff, Lw, U, 'perturb mu (tightest cert %d, mu0 /2)' % tight_idx)
neg['perturb_mu_half'] = okp
pc2 = copy.deepcopy(certs)
pc2[tight_idx]['mu'][0] = [h0, str(-F(m0))]
okn, _ = full_check(pc2, cutoff, Lw, U, 'negate one mu')
neg['negate_mu'] = okn
# perturb one h coordinate
pc3 = copy.deepcopy(certs)
hh = list(pc3[tight_idx]['mu'][-1][0]); hh[0] += 1
pc3[tight_idx]['mu'][-1] = [hh, pc3[tight_idx]['mu'][-1][1]]
okh, _ = full_check(pc3, cutoff, Lw, U, 'perturb one h')
neg['perturb_h'] = okh
# raise Lw slightly
okl, _ = full_check(certs, cutoff, F(7) + F(1, 100), U, 'Lw := 7 + 1/100 (above min certified bound 7)')
neg['Lw_7.01'] = okl
okl2, _ = full_check(certs, cutoff, Lw + F(1, 100), U, 'informational: Lw + 1/100 = 6.96 (<= 7, expected to pass)')
neg_info = {'Lw_6.96_passes': okl2}
# cutoff 29
ok29, info29 = full_check(certs, F(29), Lw, U, 'cutoff 29')
neg['cutoff29'] = ok29
neg['cutoff29_need'] = info29['need']
neg['cutoff29_missing'] = info29['missing']
# lower cutoff below allowed
okc, _ = full_check(certs, F(mincut - 1), Lw, U, 'cutoff %d (below allowed)' % (mincut - 1))
neg['cutoff_below_allowed'] = okc
# a non-sublattice v
pc4 = copy.deepcopy(certs)
pc4[0]['v'] = list(pc4[0]['v']); pc4[0]['v'][10] += 1
okv, _ = full_check(pc4, cutoff, Lw, U, 'cert v moved off sublattice')
neg['v_off_sublattice'] = okv
RES['check6c'] = neg
RES['check6c_info'] = neg_info

RES['verdict_sep'] = bool(RES['check1']['sym'] and RES['check1']['pd'] and RES['check1']['block'] and t2 > 0
                          and RES['check2']['ok'] and c3a and c3b and c3c and agree and ok5
                          and len(VA) == 506 and not any(v for k, v in neg.items() if isinstance(v, bool)))
log('VERDICT (separation + count):', 'PASS' if RES['verdict_sep'] else 'FAIL', ' total %.1fs' % (time.time() - t_start))
json.dump({'results': RES, 'vectors': [list(x) for x in sorted(set(canon(list(v)) for v in VA))]},
          open('/home/user/idea-loop/review3/sep/sep_results.json', 'w'), default=str, indent=1)
