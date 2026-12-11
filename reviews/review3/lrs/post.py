# review3: exact post-processing of the lrs output for the sector pieces.
# For each lrs vertex c (rational, lattice coords): check exactly that c in P (all 1626 rows), compute the exact tight set among P's rows,
# and keep it iff rank(tight rows) = 10 (rank mod a prime p is a lower bound for the rational rank, so rank_p = 10 proves rank 10;
# if rank_p < 10 the rank is recomputed exactly with Fractions).  Kept points = vertices of P lying in the sector.
# Then close under C6 = <W, -I> (canonical orbit key), count, and compute the exact max of c^T G c.
import json, sys, os
from fractions import Fraction as F
from math import gcd, lcm
import numpy as np
sys.path.insert(0, os.path.dirname(__file__)); from mkine import load, rows_for_P
d, G = load('../prestige-geo/chrom/covrad/outL10_28812/L10_28812.covrad.json')
H = [list(map(int, h)) for h in d['facet_vectors']]; n = 10
W = np.array(json.load(open('../prestige-geo/chrom/W_isometry.json'))['W'], dtype=object)
P = rows_for_P(G, H)
Pint = []
for r in P:
    den = lcm(*[x.denominator for x in r]); Pint.append([int(x*den) for x in r])
B = np.array([r[0] for r in Pint], dtype=np.int64); A = np.array([r[1:] for r in Pint], dtype=np.int64)
amax = int(np.abs(A).max()); bmax = int(np.abs(B).max())
Gden = lcm(*[x.denominator for r in G for x in r]); Gi = np.array([[int(x*Gden) for x in r] for r in G], dtype=object)
PR = 2305843009213693951  # 2^61-1 prime
def rank_mod(rows, p=PR):
    M = [[x % p for x in r] for r in rows]; rk = 0; m = len(M)
    for col in range(n):
        piv = next((i for i in range(rk, m) if M[i][col]), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][col], p-2, p)
        for i in range(rk+1, m):
            if M[i][col]:
                f = M[i][col]*inv % p; M[i] = [(x - f*y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
def rank_exact(rows):
    M = [[F(x) for x in r] for r in rows]; rk = 0; m = len(M)
    for col in range(n):
        piv = next((i for i in range(rk, m) if M[i][col] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(rk+1, m):
            if M[i][col] != 0:
                f = M[i][col]/M[rk][col]; M[i] = [x - f*y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
def canon(Dv, C):  # C: tuple of ints, point C/Dv in lowest terms
    g = Dv
    for x in C: g = gcd(g, x)
    return (Dv//g,) + tuple(x//g for x in C)
def images(key):
    Dv = key[0]; c = np.array(key[1:], dtype=object); out = []
    for s in (1, -1):
        y = s*c
        for k in range(3):
            out.append((Dv,) + tuple(int(v) for v in y)); y = W.dot(y)
    return out
stats = dict(lrs_points=0, in_P=0, notin_P=0, vertices_of_P=0, nonvertex=0, exact_rank_used=0, big_fallback=0)
orbits = set()
def handle(Dv, C):
    stats['lrs_points'] += 1
    Ca = np.array(C, dtype=object)
    if amax*sum(abs(x) for x in C) + bmax*Dv < 2**62:
        vals = (A.dot(np.array(C, dtype=np.int64)) + B*Dv).tolist()
    else:
        stats['big_fallback'] += 1; vals = [int(B[i])*Dv + sum(int(A[i][j])*C[j] for j in range(n)) for i in range(len(B))]
    if min(vals) < 0: stats['notin_P'] += 1; return
    stats['in_P'] += 1
    tight = [Pint[i][1:] for i, v in enumerate(vals) if v == 0]
    rk = rank_mod(tight) if len(tight) >= n else len(tight) and rank_mod(tight)
    if rk < n and len(tight) >= n:
        stats['exact_rank_used'] += 1; rk = rank_exact(tight)
    if rk < n: stats['nonvertex'] += 1; return
    stats['vertices_of_P'] += 1
    key = canon(Dv, C); orbits.add(min(canon(im[0], im[1:]) for im in images(key)))
for path in sys.argv[1:]:
    rays = 0
    for line in open(path):
        t = line.split()
        if not t or t[0] not in ('1', '0') or len(t) != n+1: continue
        if t[0] == '0': rays += 1; continue
        fr = [F(x) for x in t[1:]]; Dv = lcm(*[x.denominator for x in fr])
        handle(Dv, tuple(int(x*Dv) for x in fr))
    stats['rays_' + os.path.basename(path)] = rays
nv = 6*len(orbits); stats['orbits'] = len(orbits); stats['n_vertices_of_P'] = nv
# exact max of c^T G c over orbit reps (norm is W- and -I-invariant)
best = None; att = 0; fl = []
for key in orbits:
    Dv = key[0]; c = key[1:]
    fl.append(sum(c[i]*int(Gi[i][j])*c[j] for i in range(n) for j in range(n) if c[i] and c[j]) / (Gden*Dv*Dv))
mx = max(fl); cand = [k for k, v in zip(orbits, fl) if v > mx - 1e-9]
ex = [F(sum(k[1+i]*int(Gi[i][j])*k[1+j] for i in range(n) for j in range(n)), Gden*k[0]**2) for k in cand]
R2 = max(ex); stats['R2_max_exact'] = str(R2); stats['R2_float'] = float(R2); stats['orbits_at_max'] = sum(1 for e in ex if e == R2)
stats['vertices_at_max'] = 6*stats['orbits_at_max']
print(json.dumps(stats, indent=1))
if os.environ.get('DUMP'):
    with open(os.environ['DUMP'], 'w') as f:
        for k in sorted(orbits): f.write(' '.join(map(str, k)) + '\n')
