"""Deep-hole (covering radius) falsification search, own method.
Local ascent of f(x) = min_{c in Z^n} (c-x)^T G (c-x) from random starts:
  trust-region sequential LP: maximise t s.t. t <= |x-p|^2 + 2 (x-p)^T G d for all lattice points p with
  |x-p|^2 <= f(x)+W, |d_i| <= r; accept x+d iff f(x+d) (recomputed by full enumeration) increases.
  Since |x+d-p|^2 >= |x-p|^2 + 2(x-p)^T G d (convexity) the LP value is a lower bound over S.
At convergence: take the nearest points (within 1e-7), solve the equidistance system exactly in rationals,
recompute the exact distance by exact_min_dist (complete enumeration + exact arithmetic).
usage: deephole.py N(9|10) seed nstarts out.json"""
import sys, json, time
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from lattools import *

def f_and_near(L, x, W, guess=None):
    if guess is None:
        C, d = L.nearest(x, 1.0)
        m = d.min()
    else:
        m = guess
    C, d = L.enum(x, m + W)
    if len(d) == 0:
        C, d = L.nearest(x, m + W)
    m = d.min()
    keep = d <= m + W
    return m, C[keep], d[keep]

def ascend(L, x, W=0.6, maxit=400):
    n = L.n
    G = L.Gf
    fx, S, dS = f_and_near(L, x, W)
    r = 0.05
    it = 0
    while r > 1e-11 and it < maxit:
        it += 1
        X = x - S                       # rows x - p
        A = np.hstack([-2 * X @ G, np.ones((len(S), 1))])  # t - 2(x-p)^T G d <= |x-p|^2
        c = np.zeros(n + 1); c[-1] = -1
        res = linprog(c, A_ub=A, b_ub=dS, bounds=[(-r, r)] * n + [(None, None)], method='highs')
        if not res.success:
            r /= 4; continue
        dvec = res.x[:n]
        if -res.fun <= fx + 1e-15:
            r /= 4; continue
        xn = x + dvec
        fn, Sn, dSn = f_and_near(L, xn, W, guess=None)
        if fn > fx + 1e-15:
            x, fx, S, dS = xn, fn, Sn, dSn
            r = min(r * 2, 0.3)
        else:
            r /= 4
    return x, fx, S, dS, it

def snap(L, x, S, dS, tol=1e-7):
    n = L.n
    m = dS.min()
    T = S[dS <= m + tol]
    if len(T) < n + 1:
        return None
    p0 = T[np.argmin(dS[dS <= m + tol])]
    diffs = (T - p0).astype(float)
    # greedy choice of n independent difference rows
    rows = []
    for i in range(len(T)):
        if np.linalg.matrix_rank(diffs[rows + [i]] if rows else diffs[[i]], tol=1e-8) == len(rows) + 1:
            rows.append(i)
            if len(rows) == n: break
    if len(rows) < n:
        return None
    Gq = L.G
    def gdot(a, b):
        return sum(int(a[i]) * Gq[i][j] * int(b[j]) for i in range(n) for j in range(n) if a[i] and b[j])
    p0l = [int(v) for v in p0]
    A = []; b = []
    for i in rows:
        p = [int(v) for v in T[i]]
        dp = [p[k] - p0l[k] for k in range(n)]
        A.append([2 * sum(Gq[j][k] * dp[k] for k in range(n)) for j in range(n)])   # 2 (p-p0)^T G y
        b.append(gdot(p, p) - gdot(p0l, p0l))
    y = solve_exact(A, b)
    if y is None: return None
    r2, arg = L.exact_min_dist(y)
    # translate so that the nearest point arg[0] is the origin: vertex of Vor(0)
    return r2, y, arg

def main():
    N, seed, nstarts, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    L = Lattice(load_gram('/home/user/idea-loop/prestige-geo/chrom/lattice_28812.json', N))
    rng = np.random.default_rng(seed)
    stats = {}
    verts = {}
    best = None
    t0 = time.time()
    nfail = 0
    for s in range(nstarts):
        x0 = rng.random(N)
        x, fx, S, dS, it = ascend(L, x0)
        sn = snap(L, x, S, dS)
        if sn is None:
            nfail += 1; continue
        r2, y, arg = sn
        if abs(float(r2) - fx) > 1e-6:
            nfail += 1; continue
        key = str(r2)
        e = stats.setdefault(key, {'r2': key, 'float': float(r2), 'hits': 0, 'n_nearest': len(arg)})
        e['hits'] += 1
        # store the vertices of Vor(0) obtained by translating y by each nearest point (y - p)
        if key not in verts:
            verts[key] = {'y': [str(v) for v in y], 'nearest': [list(a) for a in arg]}
        if best is None or r2 > best:
            best = r2
        if (s + 1) % 200 == 0 or s == nstarts - 1:
            out = {'N': N, 'seed': seed, 'starts_done': s + 1, 'snap_fail': nfail, 'time_s': round(time.time() - t0, 1),
                   'best': str(best), 'best_float': float(best),
                   'values': sorted(stats.values(), key=lambda e: -e['float']), 'reps': verts}
            json.dump(out, open(outp + '.tmp', 'w'), indent=0)
            import os; os.replace(outp + '.tmp', outp)
            print(s + 1, 'best', best, float(best), 'distinct', len(stats), 'fail', nfail, round(time.time() - t0), flush=True)

if __name__ == '__main__':
    main()
