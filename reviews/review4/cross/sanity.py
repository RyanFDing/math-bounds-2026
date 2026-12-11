"""Sanity/negative tests for the exact tools + exact re-confirmation of random orbit elements."""
import sys, json, math, random
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
import numpy as np
from common import *
from confirm import confirm, E
from aut import orbit
rnd = random.Random(5)
G, _ = load_gram()
# 1. exact enumerator vs float enumerator at random rational centres
for t in range(20):
    z = [F(rnd.randint(-60, 60), 17) for _ in range(12)]
    R = F(rnd.randint(30, 60), 10)
    a = sorted(tuple(u) for u, q in E.exact(z, R))
    b = sorted(tuple(u) for u in E.flt([float(x) for x in z], float(R)) if qf(G, [F(ui) - zi for ui, zi in zip(u, z)]) <= R)
    assert a == b, (t, len(a), len(b))
print('exact vs float enumeration agree on 20 random centres')
# 2. negative tests: perturbed deep centre must fail; scaled r2 must fail
orbs = json.load(open('/home/user/idea-loop/review4/cross/orbits_1001.json'))['orbits']
deep = [o for o in orbs if o['r2'] == '8/3'][0]
z = [F(x) for x in deep['rep']]
r = confirm(z, F(8, 3)); assert r['n_inside'] == 0 and r['nP'] == 81 and r['rank'] == 12
z2 = list(z); z2[0] += F(1, 1000)
r2 = confirm(z2, F(8, 3)); print('perturbed deep centre: #inside =', r2['n_inside'], ' nP =', r2['nP']); assert r2['n_inside'] > 0
r3 = confirm(z, F(8, 3) - F(1, 10**6)); assert r3['nP'] == 0
r4 = confirm(z, F(8, 3) + F(1, 10**6)); assert r4['n_inside'] == 81
print('negative tests behave as required')
# 3. exact re-confirmation of random orbit elements (checks the automorphism action numerically independent of the search)
gens = [np.array(M, dtype=np.int64) for M in json.load(open('/home/user/idea-loop/review4/cross/aut_gens.json'))]
for o in orbs:
    zz = [F(x) for x in o['rep']]; den = 1
    for t in zz: den = den * t.denominator // math.gcd(den, t.denominator)
    a = tuple(int(t * den) % den for t in zz)
    orb = sorted(orbit(a, den, gens))
    sample = orb if len(orb) <= 300 else rnd.sample(orb, 300)
    st = {}
    for b in sample:
        rr = confirm([F(x, den) for x in b], F(o['r2']))
        P = rr['P']
        vol = abs(det_frac([[x - y for x, y in zip(p, P[0])] for p in P[1:]])) if len(P) == 13 else None
        s = (rr['n_inside'], rr['nP'], rr['rank'], rr['interior'], rr['in_dual'], vol)
        st[s] = st.get(s, 0) + 1
    print('orbit r2', o['r2'], 'size', len(orb), 'checked', len(sample), '(n_inside, nP, rank, interior, in_dual, normvol if simplex):', st)
# 4. deep/shallow orbits == cosets of K12*/K12 with min norm 8/3 / 2
cos = json.load(open('/home/user/idea-loop/review4/cross/cosets.json'))
for o in orbs:
    if o['den'] != 3: continue
    a = tuple(int(F(x) * 3) % 3 for x in o['rep'])
    orb = orbit(a, 3, gens)
    cs = {tuple(int(F(x) * 3) % 3 for x in c['z']) for c in cos if c['min_norm'] == o['r2']}
    print('r2', o['r2'], ': orbit == {cosets with min norm r2}:', orb == cs, len(orb), len(cs))
