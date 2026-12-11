"""Task 3 driver: random Delaunay-cell location (several sampling schemes) + climbing to local maxima of dist(., K12);
every class found is confirmed exactly (confirm.py). Output: search_classes.json, search_log.txt"""
import sys, time, json, math
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from walk import *
from confirm import confirm, E
from common import inv_frac

OUT = '/home/user/idea-loop/review4/cross/'
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12345
NU, NV, NE, NK = [int(t) for t in (sys.argv[2:6] if len(sys.argv) > 5 else (20000, 5000, 5000, 5000))]
rng = np.random.default_rng(seed)
log = open(OUT + f'search_log_{seed}.txt', 'w')
def P(*a):
    s = ' '.join(str(t) for t in a); print(s); log.write(s + '\n'); log.flush()

minv = [np.array(u) for u, q in E.exact([F(0)]*12, F(4)) if q == 4]
assert len(minv) == 756
Ginv = inv_frac(G_int)
dualbasis = np.array([[float(t) for t in r] for r in Ginv])   # rows = dual basis vectors in lattice coords (G^{-1} e_i)

classes = {}   # key(str) -> dict
def kstr(k): return ','.join(f'{t.numerator}/{t.denominator}' for t in k)

def record(basis, scheme):
    ze, r2e = exact_circum(basis)
    k = kstr(key_of(ze))
    c = classes.get(k)
    if c is None:
        res = confirm(ze, r2e)
        c = {'z': [str(t) for t in ze], 'r2': str(r2e), 'nP': res['nP'], 'n_inside': res['n_inside'], 'rank': res['rank'],
             'in_dual': res['in_dual'], 'interior': res['interior'], 'bary_is_z': res['bary_is_z'],
             'on_boundary': res.get('on_boundary'), 'hits': {}, 'climb_end': 0}
        if res['n_inside'] != 0 or res['rank'] != 12:
            P('!!! exact confirmation FAILED', k, r2e, res['n_inside'], res['rank'])
        classes[k] = c
    c['hits'][scheme] = c['hits'].get(scheme, 0) + 1
    return k, ze, r2e

def climb(ze, k0, maxsteps=60):
    k = k0; z = np.array([float(t) for t in ze])
    for s in range(maxsteps):
        x = z + 1e-6 * rng.standard_normal(12)
        b, zf, r2, it = locate(x)
        k2, ze2, r2e2 = record(b, 'climbstep')
        if k2 == k:
            return k, s
        k = k2; z = np.array([float(t) for t in ze2])
    return None, maxsteps

t0 = time.time()
def gen(scheme, N):
    for i in range(N):
        if scheme == 'U': x = rng.random(12)
        elif scheme == 'V': x = 1e-3 * rng.standard_normal(12)
        elif scheme == 'E': x = minv[rng.integers(756)] / 2.0 + 1e-3 * rng.standard_normal(12)
        elif scheme == 'K':
            c = rng.integers(0, 3, 12) @ dualbasis   # random element of K12* (coset reps from 3*dual basis combos)
            x = c + 1e-3 * rng.standard_normal(12)
        yield x
nclimb = 0
for scheme, N in (('U', NU), ('V', NV), ('E', NE), ('K', NK)):
    for i, x in enumerate(gen(scheme, N)):
        b, zf, r2, it = locate(x)
        k, ze, r2e = record(b, scheme)
        c = classes[k]
        if c['interior'] is not True:
            kend, steps = climb(ze, k)
            nclimb += 1
            if kend is None: P('climb did not terminate from', k)
            else: classes[kend]['climb_end'] += 1
        if (i + 1) % 2000 == 0:
            tal = {}
            for cc in classes.values():
                h = cc['hits'].get(scheme, 0)
                if h: tal[cc['r2']] = tal.get(cc['r2'], 0) + h
            P(scheme, i + 1, 'classes', len(classes), 'tally', tal, 'climbs', nclimb, 't', round(time.time() - t0))
    json.dump(classes, open(OUT + f'search_classes_{seed}.json', 'w'))
json.dump(classes, open(OUT + f'search_classes_{seed}.json', 'w'))
P('done', round(time.time() - t0))
