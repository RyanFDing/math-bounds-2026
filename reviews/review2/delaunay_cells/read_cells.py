"""Parse delaunay_L10_cells.txt (or .xz), recompute all counts and the volume sum exactly, print PASS.
Usage: python3 read_cells.py FILE [lattice_21609.json]
Checks: header counts; key/orbit_size from group; sorted order; volume sum = 10!; max r2.
With the lattice file also: for every cell all points are at squared distance r2 from the centre (exact Fractions)."""
import sys, json, lzma
from fractions import Fraction as Fr
from math import factorial
fn = sys.argv[1]; lat = sys.argv[2] if len(sys.argv) > 2 else None
f = lzma.open(fn, 'rt') if fn.endswith('.xz') else open(fn)
hdr = {}; grp = []; rows = []
for ln in f:
    if ln.startswith('#'):
        if ln.startswith('# group_element: '):
            grp.append([[int(x) for x in r.split(',')] for r in ln.split(': ', 1)[1].strip().split(';')])
        elif ': ' in ln: k, v = ln[2:].split(': ', 1); hdr[k.split()[0] if k.startswith('delaunay') else k] = v.strip()
        continue
    k, c, r2, osz, vol, npt, pts = ln.rstrip('\n').split('\t')
    rows.append((tuple(Fr(x) for x in k.split(',')), [Fr(x) for x in c.split(',')], Fr(r2), int(osz), int(vol), int(npt),
                 [tuple(int(x) for x in p.split(',')) for p in pts.split(';')]))
n = 10
G = None
if lat:
    G = [[Fr(x) for x in r] for r in json.load(open(lat))['gram']]
assert len(grp) == int(hdr['group_order'].split()[0]) == 6
fp = lambda x: x - (x.numerator // x.denominator)
orbits = len(rows); classes = osz_sum = vol_sum = verts = 0; maxr2 = Fr(0); sizes = {}; prev = None
for key, c, r2, osz, vol, npt, pts in rows:
    assert prev is None or prev < key, "not strictly sorted by key"; prev = key
    imgs = {tuple(fp(sum(g[i][j] * c[j] for j in range(n))) for i in range(n)) for g in grp}
    assert min(imgs) == key and len(imgs) == osz, ("key/orbit size mismatch", key)
    assert len(pts) == npt and len(set(pts)) == npt
    classes += osz; vol_sum += osz * vol; verts += osz * npt; maxr2 = max(maxr2, r2); sizes[npt] = sizes.get(npt, 0) + 1
    if G:
        for p in pts:
            d = [c[i] - p[i] for i in range(n)]
            assert sum(d[i] * G[i][j] * d[j] for i in range(n) for j in range(n)) == r2, ("not equidistant", key)
exp = json.loads(hdr['cells_by_size'])
assert orbits == int(hdr['orbits']) and classes == int(hdr['classes_mod_L']), (orbits, classes)
assert {str(s): m for s, m in sorted(sizes.items())} == exp
assert verts == int(hdr['vor0_vertices']) and str(maxr2) == hdr['max_r2']
assert vol_sum == factorial(10) == 3628800 == int(hdr['volume_sum_normalised'].split()[0])
print("orbits", orbits, "classes_mod_L", classes, "vor0_vertices", verts, "volume_sum", vol_sum, "= 10!", "max_r2", maxr2, "cells_by_size", dict(sorted(sizes.items())))
print("equidistance check:", "done" if G else "skipped (no lattice file)")
print("PASS")
