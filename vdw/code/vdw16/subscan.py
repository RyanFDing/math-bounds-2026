#!/usr/bin/env python3
# Scan cyclic multiplier subgroups H=<g> of (Z/m)^* for cyclic r-colourings of Z_m (colour-fixing c(gx)=c(x)), m in [mlo,mhi].
# Orbits that contain a cyclic 3-AP (or x, x+m/2 for even m) make the cell infeasible and are skipped.
# usage: subscan.py r mlo mhi vmin vmax iters restarts nseeds tag [worker nworkers]
import sys, subprocess, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
r, mlo, mhi, vmin, vmax, iters, restarts, nseeds = map(int, sys.argv[1:9]); tag = sys.argv[9]
wk, nw = (int(sys.argv[10]), int(sys.argv[11])) if len(sys.argv) > 11 else (0, 1)
OUT = HERE + '/../cands'; os.makedirs(OUT, exist_ok=True)

def check_doubled(s, r):
    c = [int(ch, 36) for ch in s] * 2; n = len(c)
    for d in range(1, n // 2 + 1):
        for a in range(n - 2 * d):
            if c[a] == c[a + d] == c[a + 2 * d]: return False
    return max(c) < r

def cells(m):
    units = [g for g in range(2, m) if math.gcd(g, m) == 1]
    seen = set(); res = []
    for g in units:
        H = [1]; x = g
        while x != 1: H.append(x); x = x * g % m
        key = min(H[1:]) if len(H) > 1 else 1
        fs = frozenset(H)
        if fs in seen: continue
        seen.add(fs)
        # orbits
        orb = [-1] * m; V = 0; ok = True
        for x0 in range(m):
            if orb[x0] >= 0: continue
            O = sorted({x0 * h % m for h in H})
            for y in O: orb[y] = V
            V += 1
            if V > vmax: ok = False; break
            S = set(O)
            if len(O) > 1:
                for a in O:
                    for b in O:
                        if a != b and (2 * b - a) % m in S and (2 * b - a) % m != b: ok = False; break
                    if not ok: break
                if m % 2 == 0 and ok:
                    if any((a + m // 2) % m in S for a in O): ok = False
            if not ok: break
        if ok and vmin <= V <= vmax: res.append((V, len(H), g))
    return res

todo = []
for m in range(mlo, mhi + 1):
    if (m - mlo) % nw != wk: continue
    for (V, h, g) in cells(m): todo.append((m, V, h, g))
todo.sort(key=lambda t: (t[1], t[0]))
print('ncells', len(todo), flush=True)
for (m, V, h, g) in todo:
    for sd in range(1, nseeds + 1):
        out = subprocess.run([HERE + '/shifttabu', str(m), str(r), str(sd), str(iters), str(restarts), f'{g}:0'], capture_output=True, text=True).stdout
        lines = out.strip().split('\n')
        print(lines[0][:100], 'h', h, 'sd', sd, flush=True)
        if 'INFEAS' in lines[0]: break
        if len(lines) > 1 and lines[1].startswith('SOL'):
            s = lines[1].split()[1]; ok = check_doubled(s, r)
            fn = f'{OUT}/W_{r}_3_n{2*m}_{tag}_m{m}_g{g}.txt'
            open(fn, 'w').write(f"{2*m} {r} " + ' '.join(['3'] * r) + '\n' + (s + s) + '\n')
            print('FOUND', m, 2 * m, 'check', ok, fn, flush=True); break
