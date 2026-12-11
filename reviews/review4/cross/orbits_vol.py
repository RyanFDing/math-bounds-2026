"""Orbits (under <random automorphisms> x translations) of all classes found by the search, exact volumes,
and the volume-sum completeness test: sum over orbits |orbit| * normvol == 12!  (lattice coordinates)."""
import sys, json, math, time
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
import numpy as np
from common import *
from aut import orbit
from volumes import cell_points, norm_volume

seed = sys.argv[1] if len(sys.argv) > 1 else '1001'
classes = json.load(open(f'/home/user/idea-loop/review4/cross/search_classes_{seed}.json'))
gens = [np.array(M, dtype=np.int64) for M in json.load(open('/home/user/idea-loop/review4/cross/aut_gens.json'))]
def num_den(zs):
    z = [F(t) for t in zs]; den = 1
    for t in z: den = den * t.denominator // math.gcd(den, t.denominator)
    return tuple(int(t * den) % den for t in z), den
orbits = []   # list of dicts
assigned = {}
t0 = time.time()
for k, c in sorted(classes.items(), key=lambda kv: (F(kv[1]['r2']), kv[0]), reverse=True):
    a, den = num_den(c['z'])
    if (a, den) in assigned: continue
    orb = orbit(a, den, gens)
    oid = len(orbits)
    for b in orb: assigned[(b, den)] = oid
    z = [F(t) for t in c['z']]
    P = cell_points(z, F(c['r2']))
    vol = norm_volume(P, tag=f'orb{oid}', facets_out=f'/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/cross/orb{oid}.lrsout')
    orbits.append({'rep': c['z'], 'r2': c['r2'], 'den': den, 'size': len(orb), 'nP': len(P), 'normvol': str(vol),
                   'interior': c['interior'], 'in_dual': c['in_dual']})
    print('orbit', oid, 'r2', c['r2'], 'den', den, 'size', len(orb), 'nP', len(P), 'normvol', vol, 't', round(time.time() - t0, 1), flush=True)
# how many found classes per orbit
cnt = {}
for k, c in classes.items():
    a, den = num_den(c['z']); cnt[assigned[(a, den)]] = cnt.get(assigned[(a, den)], 0) + 1
tot = sum(F(o['normvol']) * o['size'] for o in orbits)
print('found classes per orbit:', cnt)
print('sum |orbit| * normvol =', tot, ' 12! =', math.factorial(12), ' equal:', tot == math.factorial(12))
json.dump({'orbits': orbits, 'total': str(tot)}, open(f'/home/user/idea-loop/review4/cross/orbits_{seed}.json', 'w'), indent=1)
