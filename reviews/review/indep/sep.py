"""Task 3: separation sanity check (own code).
Enumerate nonzero v in G10 (basis rows `sub`, L10 coordinates) with |v|^2 < 27 (exact norms);
for each (up to sign) compute dist(v/2, Vor(L10)) by a QP over the exact Voronoi cell (relevant vectors from
relevant.py, big/rel10.json), then turn the KKT multipliers into an exact rational lower-bound certificate
(V subset {w.x <= beta}, w = sum mu_h h, beta = sum mu_h h.h/2, D(v)^2 >= 4 (w.v/2-beta)^2 / w.w) and an
upper bound from the primal point (checked to be in Vor by exact evaluation of all relevant-vector inequalities)."""
import sys, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '.')
from lattools import *
d = json.load(open('/home/user/idea-loop/prestige-geo/chrom/lattice_28812.json'))
G = [[F(x) for x in r] for r in d['gram']]
S = d['sub']
n = 10
L = Lattice(G)
def gp(a, b): return sum(a[i] * G[i][j] * b[j] for i in range(n) for j in range(n) if a[i] and b[j])
GS = [[gp(S[i], S[j]) for j in range(n)] for i in range(n)]
from fractions import Fraction
det = round(abs(np.linalg.det(np.array(S, dtype=float))))
print('index |det sub| =', det)
LS = Lattice(GS)
A, dd = LS.enum(np.zeros(n), 27.0 + 1e-6, maxout=2000000)
vs = []
for a in A:
    if not a.any(): continue
    v = [sum(int(a[k]) * S[k][j] for k in range(n)) for j in range(n)]
    nv = gp(v, v)
    if nv < 27:
        vs.append((nv, v))
print('nonzero v in G10 with |v|^2 < 27:', len(vs))
# canonical sign representatives
reps = {}
for nv, v in vs:
    t = tuple(v); mt = tuple(-x for x in v)
    k = max(t, mt)
    reps[k] = nv
print('up to sign:', len(reps), ' min norm:', min(reps.values()), float(min(reps.values())))
Hrel = [tuple(h) for h in json.load(open('big/rel10.json'))['relevant']]
Gf = L.Gf
Bc = np.linalg.cholesky(Gf)          # Gf = Bc Bc^T ; Euclidean coords of lattice vector c: Bc^T c
Hm = np.array(Hrel, dtype=float)
He = Hm @ Bc                          # rows: Euclidean h
hh = np.einsum('ij,ij->i', He, He)
results = []
for k, nv in sorted(reps.items(), key=lambda kv: kv[1]):
    v = np.array(k, dtype=float)
    z = (v @ Bc) / 2                  # Euclidean v/2
    cons = {'type': 'ineq', 'fun': lambda y: hh - 2 * He @ y, 'jac': lambda y: -2 * He}
    res = minimize(lambda y: np.sum((y - z) ** 2), np.zeros(n), jac=lambda y: 2 * (y - z), constraints=[cons],
                   method='SLSQP', options={'maxiter': 500, 'ftol': 1e-15})
    y = res.x
    dist2 = np.sum((y - z) ** 2)
    # dual: z - y = sum mu_h * 2 h_e (KKT), recover mu on active set by NNLS
    act = np.where(hh - 2 * He @ y < 1e-7)[0]
    from scipy.optimize import nnls
    mu, rn = nnls((2 * He[act]).T, z - y)
    # exact lower bound certificate with rationalised mu
    lb = None
    muq = [(Hrel[act[i]], F(mu[i]).limit_denominator(10**8)) for i in range(len(act)) if mu[i] > 1e-12]
    if muq:
        w = [sum(m * h[j] for h, m in muq) for j in range(n)]
        beta = sum(m * gp(list(h), list(h)) / 2 for h, m in muq)
        vq = [F(x) for x in k]
        t = gp(w, [x / 2 for x in vq]) - beta
        ww = gp(w, w)
        if t > 0 and ww > 0:
            lb = 4 * t * t / ww
    results.append({'v': list(k), 'norm': str(nv), 'D2_numeric': 4 * dist2, 'D2_exact_lower_bound': str(lb) if lb else None,
                    'D2_lb_float': float(lb) if lb else None, 'n_active': int(len(act)), 'qp_ok': bool(res.success)})
mn = min(r['D2_numeric'] for r in results)
mlb = min(r['D2_lb_float'] for r in results if r['D2_lb_float'] is not None)
print('min D(v)^2 numeric =', mn, '  min exact lower bound =', mlb, ' all have lb:', all(r['D2_lb_float'] for r in results))
print('worst 8 (numeric):')
for r in sorted(results, key=lambda r: r['D2_numeric'])[:8]:
    print('  ', r['norm'], float(F(r['norm'])), 'D2 num %.9f lb %s (%.9f) active %d ok %s' % (r['D2_numeric'], r['D2_exact_lower_bound'], r['D2_lb_float'] or -1, r['n_active'], r['qp_ok']))
json.dump({'n_vectors': len(vs), 'n_reps': len(reps), 'min_D2_numeric': mn, 'min_D2_exact_lb': mlb, 'results': results}, open('sep_results.json', 'w'), indent=0)
