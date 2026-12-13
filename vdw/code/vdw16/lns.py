#!/usr/bin/env python3
# LNS + SAT growth: from a valid r-colouring of [0,L), add a point at the back (or front), free its "blockers"
# (points q,s with {p,q,s} an AP and c(q)=c(s)) and a random sample of second-level blockers, and solve the
# recolouring of the free set with CaDiCaL, everything else fixed. Repeat.
# usage: lns.py INFILE r Lmax seed OUTPREFIX [k2 list e.g. 300,800,1500,3000] [conf_budget]
import sys, random, time
from pysat.solvers import Solver

def load(fn):
    t = open(fn).read().split(); n = int(t[0]); r0 = int(t[1]); s = ''.join(t[2 + r0:]); return [int(ch, 36) for ch in s]

def blockers(col, L, p):
    out = set(); cp = None
    for d in range(1, L):
        hit = False
        if p + 2 * d < L:
            hit = True
            if col[p + d] == col[p + 2 * d]: out.add(p + d); out.add(p + 2 * d)
        if p - d >= 0 and p + d < L:
            hit = True
            if col[p - d] == col[p + d]: out.add(p - d); out.add(p + d)
        if p - 2 * d >= 0:
            hit = True
            if col[p - 2 * d] == col[p - d]: out.add(p - 2 * d); out.add(p - d)
        if not hit: break
    return out

def sat(col, r, L, F, budget):
    F = sorted(F); Fs = set(F); idx = {}
    nv = 0
    for p in F:
        for c in range(r): nv += 1; idx[(p, c)] = nv
    cls = [[idx[(p, c)] for c in range(r)] for p in F]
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
        fx = [col[q] for q in pts if q not in Fs]; fr = [q for q in pts if q in Fs]
        if fx:
            if any(c != fx[0] for c in fx): continue
            cols = [fx[0]]
        else: cols = range(r)
        for c in cols: cls.append([-idx[(q, c)] for q in fr])
    S = Solver(name='cadical195', bootstrap_with=cls)
    S.conf_budget(budget)
    res = S.solve_limited()
    out = None
    if res:
        m = set(v for v in S.get_model() if v > 0); out = col[:]
        for p in F: out[p] = next(c for c in range(r) if idx[(p, c)] in m)
    S.delete()
    return res, out

def check(c):
    n = len(c)
    for d in range(1, n // 2 + 1):
        for a in range(n - 2 * d):
            if c[a] == c[a + d] == c[a + 2 * d]: return False
    return True

D = '0123456789abcdefghijklmnopqrstuvwxyz'
if __name__ == '__main__':
    col = load(sys.argv[1]); r = int(sys.argv[2]); Lmax = int(sys.argv[3]); seed = int(sys.argv[4]); pre = sys.argv[5]
    ks = [int(x) for x in (sys.argv[6] if len(sys.argv) > 6 else '0,300,800,1500,3000').split(',')]
    budget = int(sys.argv[7]) if len(sys.argv) > 7 else 200000
    rng = random.Random(seed)
    while len(col) < Lmax:
        done = False
        for side in ('back', 'front'):
            c2 = col + [0] if side == 'back' else [0] + col
            L = len(c2); p = L - 1 if side == 'back' else 0
            B1 = blockers(c2, L, p) - {p}
            for k in ks:
                for rep in range(3 if k else 1):
                    F = {p} | B1
                    if k:
                        cand = set()
                        for q in rng.sample(sorted(B1), min(len(B1), max(1, k // 40))): cand |= blockers(c2, L, q)
                        cand -= F
                        F |= set(rng.sample(sorted(cand), min(k, len(cand))))
                    t0 = time.time(); res, out = sat(c2, r, L, F, budget)
                    print(f'L={L} side={side} k={k} rep={rep} free={len(F)} res={res} t={time.time()-t0:.1f}', flush=True)
                    if res:
                        assert check(out); col = out; done = True
                        open(pre + '_best.txt', 'w').write(f"{len(col)} {r} " + ' '.join(['3'] * r) + '\n' + ''.join(D[x] for x in col) + '\n')
                        break
                if done: break
            if done: break
        if not done: print('stuck at', len(col)); break
