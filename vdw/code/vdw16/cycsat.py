#!/usr/bin/env python3
# Exact SAT for a cyclic colour-fixing cell: r-colouring of the V orbits of H=<g> on Z_m with no monochromatic cyclic 3-AP.
# Constraints from `DUMPCON=file shifttabu m r 1 1 1 g:0` (lines "u v w" for triples, "u w" for binaries).
# Symmetry breaking: orbit v may only use colours <= v (colour relabelling by first use).
# usage: cycsat.py m r g [time_limit_s] [solver]
import sys, os, subprocess, time, threading
from pysat.solvers import Solver
HERE = os.path.dirname(os.path.abspath(__file__))
m, r, g = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); tl = float(sys.argv[4]) if len(sys.argv) > 4 else 600
sname = sys.argv[5] if len(sys.argv) > 5 else 'cadical195'
fn = f'/tmp/claude-0/-home-user/83ab142b-3dee-583e-8141-56cced08513c/scratchpad/con_{m}_{g}.txt'
out = subprocess.run([HERE + '/shifttabu', str(m), str(r), '1', '1', '1', f'{g}:0'], env={**os.environ, 'DUMPCON': fn}, capture_output=True, text=True).stdout
if 'INFEAS' in out: print('INFEASIBLE cell'); sys.exit(0)
lines = open(fn).read().split('\n'); V, nT, nB = map(int, lines[0].split())
x = lambda v, c: v * r + c + 1
cls = []
for v in range(V):
    cls.append([x(v, c) for c in range(min(r, v + 1))])
    for c in range(v + 1, r): cls.append([-x(v, c)])
for l in lines[1:]:
    t = l.split()
    if len(t) == 3:
        u, v, w = map(int, t)
        for c in range(r): cls.append([-x(u, c), -x(v, c), -x(w, c)])
    elif len(t) == 2:
        u, w = map(int, t)
        for c in range(r): cls.append([-x(u, c), -x(w, c)])
S = Solver(name=sname, bootstrap_with=cls)
timer = threading.Timer(tl, lambda: S.interrupt()); timer.start()
t0 = time.time(); res = S.solve_limited(expect_interrupt=True); timer.cancel()
print(f'm={m} r={r} g={g} V={V} T={nT} B={nB} res={res} time={time.time()-t0:.1f}', flush=True)
if res:
    mod = set(v for v in S.get_model() if v > 0)
    colv = [next(c for c in range(r) if x(v, c) in mod) for v in range(V)]
    # map orbits back to Z_m
    orb = [-1] * m; k = 0
    H = [1]; y = g % m
    while y != 1: H.append(y); y = y * g % m
    # shifttabu numbers orbits in order of smallest element x0 = 0..m-1 (BFS order irrelevant for labels)
    for x0 in range(m):
        if orb[x0] >= 0: continue
        for h in H: orb[x0 * h % m] = k
        k += 1
    assert k == V
    s = ''.join('0123456789abcdefghijklmnopqrstuvwxyz'[colv[orb[i]]] for i in range(m))
    o = f'{HERE}/../cands/W_{r}_3_n{2*m}_cyc_m{m}_g{g}.txt'
    open(o, 'w').write(f'{2*m} {r} ' + ' '.join(['3'] * r) + '\n' + s + s + '\n'); print('WROTE', o)
