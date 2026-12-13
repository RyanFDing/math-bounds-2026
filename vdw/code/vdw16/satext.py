#!/usr/bin/env python3
# SAT extension: colour [0,L) with r colours, positions outside the free set F fixed to a base colouring,
# no monochromatic 3-AP. Base = periodic continuation of a cyclic colouring of Z_N (from a doubled record file), or any file.
# usage: satext.py BASEFILE N r L FREESPEC [timeout_s] [OUT]
#   FREESPEC: comma-separated intervals lo:hi (half-open), may use N and L symbols, e.g. "0:40,N-20:N+40,2*N-20:L"
import sys, time, itertools
from pysat.solvers import Solver

def load(fn):
    t = open(fn).read().split(); n = int(t[0]); r0 = int(t[1]); s = ''.join(t[2 + r0:])
    if len(s) == n: return [int(ch, 36) for ch in s]
    return [int(x) for x in t[2 + r0:]]

def solve(base, N, r, L, free, timeout=600, solver='cd19', allowed=None):
    b = [base[p % N] if N else base[p] for p in range(L)]
    F = sorted(set(p for p in free if 0 <= p < L)); Fs = set(F)
    idx = {}; nv = 0
    for p in F:
        for c in range(r):
            nv += 1; idx[(p, c)] = nv
    cls = []
    for p in F:
        cs = allowed(p) if allowed else range(r)
        cls.append([idx[(p, c)] for c in cs])
    aps = set()
    for p in F:
        for d in range(1, L):
            hit = False
            if p + 2 * d < L: aps.add((p, d)); hit = True
            if p - d >= 0 and p + d < L: aps.add((p - d, d)); hit = True
            if p - 2 * d >= 0: aps.add((p - 2 * d, d)); hit = True
            if not hit: break
    for (a, d) in aps:
        pts = (a, a + d, a + 2 * d)
        fx = [b[q] for q in pts if q not in Fs]; fr = [q for q in pts if q in Fs]
        if fx:
            if any(c != fx[0] for c in fx): continue
            cols = [fx[0]]
        else: cols = range(r)
        for c in cols: cls.append([-idx[(q, c)] for q in fr])
    S = Solver(name=solver, bootstrap_with=cls)
    t0 = time.time()
    res = S.solve()
    out = None
    if res:
        m = set(v for v in S.get_model() if v > 0)
        out = b[:]
        for p in F:
            out[p] = next(c for c in range(r) if idx[(p, c)] in m)
    S.delete()
    return res, out, len(F), len(cls), time.time() - t0

def check(c):
    n = len(c)
    for d in range(1, n // 2 + 1):
        for a in range(n - 2 * d):
            if c[a] == c[a + d] == c[a + 2 * d]: return False
    return True

def write(fn, c, r):
    D = '0123456789abcdefghijklmnopqrstuvwxyz'
    open(fn, 'w').write(f"{len(c)} {r} " + ' '.join(['3'] * r) + '\n' + ''.join(D[x] for x in c) + '\n')

if __name__ == '__main__':
    base = load(sys.argv[1]); N = int(sys.argv[2]); r = int(sys.argv[3]); L = int(sys.argv[4]); spec = sys.argv[5]
    to = int(sys.argv[6]) if len(sys.argv) > 6 else 600; out = sys.argv[7] if len(sys.argv) > 7 else None
    free = []
    for iv in spec.split(','):
        lo, hi = iv.split(':'); free += range(eval(lo, {'N': N, 'L': L}), eval(hi, {'N': N, 'L': L}))
    res, col, nf, nc, dt = solve(base, N, r, L, free, to)
    print('L', L, 'free', nf, 'clauses', nc, 'res', res, 'time %.1f' % dt, flush=True)
    if res:
        ok = check(col); print('check', ok)
        if ok and out: write(out, col, r); print('wrote', out)
