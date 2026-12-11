"""Task 5 (done last): compare my centres (search classes and their automorphism orbits) with the producer lists."""
import sys, json, math, lzma
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
import numpy as np
from fractions import Fraction as F
from aut import orbit
R = '/home/user/idea-loop/r12/records/chi14/'
d = json.load(open(R + 'k12_holes.json'))
prod = {}   # (den, tuple mod den) -> (type name, r2)
for t in d['types']:
    den = t['den']
    if 'centres' in t: rows = t['centres']
    else: rows = [list(map(int, l.split())) for l in lzma.open(R + t['centres_file'], 'rt') if l.strip()]
    nrow = 0
    for r in rows:
        k = (den, tuple(int(x) % den for x in r))
        if k in prod: print('DUPLICATE in producer list', t['name'], k)
        prod[k] = (t['name'], t['r2']); nrow += 1
    print('producer type', t['name'], 'r2', t['r2'], 'den', den, 'rows', nrow)
def key(zs):
    z = [F(x) for x in zs]; den = 1
    for t in z: den = den * t.denominator // math.gcd(den, t.denominator)
    return den, tuple(int(t * den) % den for t in z)
def lookup(zs):
    den, a = key(zs)
    if (den, a) in prod: return prod[(den, a)]
    # producer may use a non-reduced denominator (e.g. den 9 list containing den-3 points): try multiples
    for (D, b), v in ():
        pass
    for D in sorted({k[0] for k in prod}):
        if D % den == 0:
            b = tuple((x * (D // den)) % D for x in a)
            if (D, b) in prod: return prod[(D, b)]
    return None
classes = json.load(open('/home/user/idea-loop/review4/cross/search_classes_1001.json'))
bad = 0; ok = 0
for k, c in classes.items():
    v = lookup(c['z'])
    if v is None or F(v[1]) != F(c['r2']):
        bad += 1; print('NOT LISTED / r2 mismatch:', c['z'], c['r2'], v)
    else: ok += 1
print('search classes: listed with same r2:', ok, ' defects:', bad)
# full orbits vs lists
gens = [np.array(M, dtype=np.int64) for M in json.load(open('/home/user/idea-loop/review4/cross/aut_gens.json'))]
orbs = json.load(open('/home/user/idea-loop/review4/cross/orbits_1001.json'))['orbits']
mine = set()
for o in orbs:
    den, a = key(o['rep'])
    orb = orbit(a, den, gens)
    miss = 0
    for b in orb:
        v = lookup([F(x, den) for x in b])
        if v is None or F(v[1]) != F(o['r2']): miss += 1
        mine.add((den, b))
    print('orbit r2', o['r2'], 'size', len(orb), 'not in producer list with same r2:', miss)
extra = [k for k in prod if k not in mine]
print('producer centres total', len(prod), '; producer centres not in my orbits:', len(extra))
