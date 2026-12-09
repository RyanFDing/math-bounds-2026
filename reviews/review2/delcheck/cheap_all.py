"""delcheck: full (all orbits) cheap checks on deltile classes.pkl with own code.
Usage: cheap_all.py classes.pkl lattice.json W.json"""
import sys, os, json, pickle, time
from fractions import Fraction as Fr
from math import lcm, factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import load_lattice, det_bareiss, affrank, enum_ball, ldl
t0 = time.time()
PKL, LAT, WF = sys.argv[1:4]
n, G = load_lattice(LAT)
d = pickle.load(open(PKL, "rb"))
grp, classes = d["grp"], d["classes"]
print("loaded", len(classes), "classes, |grp| =", len(grp), "%.0fs" % (time.time() - t0), flush=True)
res = {}
# ---- group ----
I = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
def mul(a, b): return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)) for i in range(n))
GS = {tuple(map(tuple, g)) for g in grp}
assert len(GS) == len(grp)
for g in GS:
    assert all(isinstance(x, int) for r in g for x in r)
    assert abs(det_bareiss(g)) == 1
    gtGg = [[sum(g[k][i] * G[k][l] * g[l][j] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
    assert gtGg == G
assert I in GS and tuple(tuple(-x for x in r) for r in I) in GS
assert all(mul(a, b) in GS for a in GS for b in GS)
W = [tuple(map(tuple, w)) for w in json.load(open(WF))]
assert all(w in GS for w in W)
gen = {I}; fr = [I]
gens = W + [tuple(tuple(-x for x in r) for r in I)]
while fr:
    nf = []
    for a in fr:
        for g in gens:
            p = mul(g, a)
            if p not in gen: gen.add(p); nf.append(p)
    fr = nf
assert gen == GS
res["group"] = "order %d, all integer det +-1 isometries of G, closed, = <W,-I>" % len(GS)
print(res["group"], flush=True)
# ---- per class ----
den = 1
for r in G:
    for x in r: den = lcm(den, x.denominator)
Gi = [[int(x * den) for x in r] for r in G]
nz = [(i, j, Gi[i][j]) for i in range(n) for j in range(n) if Gi[i][j] != 0]
def qint(w): return sum(a * w[i] * w[j] for i, j, a in nz)
def fk(c): return tuple(x - (x.numerator // x.denominator) for x in c)
def app(g, x): return [sum(g[i][j] * x[j] for j in range(n)) for i in range(n)]
volsum = 0; nmodL = 0; vsum = 0; maxr2 = Fr(0); bysize = {}; nsimp = 0; simp_vol_ok = 0
r2s = {}
for cnt, (key, (c, pts, r2, osz, vol)) in enumerate(classes.items()):
    assert len(c) == n and all(isinstance(x, Fr) for x in c)
    assert isinstance(pts, tuple) and list(pts) == sorted(set(pts)) and all(len(p) == n and all(isinstance(x, int) for x in p) for p in pts)
    keys = {fk(app(g, c)) for g in GS}
    assert min(keys) == key, ("key mismatch", key)
    assert len(keys) == osz, ("orbit size", key)
    Dc = 1
    for x in c: Dc = lcm(Dc, x.denominator)
    C = [int(x * Dc) for x in c]
    target = r2 * den * Dc * Dc
    assert target.denominator == 1
    for s in pts:
        w = [C[i] - Dc * s[i] for i in range(n)]
        assert qint(w) == target, ("not cospherical", key)
    assert len(pts) >= n + 1
    if len(pts) == n + 1:
        p0 = pts[0]
        v = abs(det_bareiss([[a - b for a, b in zip(p, p0)] for p in pts[1:]]))
        assert v == vol and v > 0, ("simplex volume", key, v, vol)
        nsimp += 1
    else:
        assert affrank(list(pts)) == n
    assert isinstance(vol, int) and vol >= 1
    volsum += osz * vol; nmodL += osz; vsum += osz * len(pts)
    if r2 > maxr2: maxr2 = r2
    r2s[r2] = r2s.get(r2, 0) + osz * len(pts)
    bysize[len(pts)] = bysize.get(len(pts), 0) + 1
    if cnt % 20000 == 0: print(cnt, "%.0fs" % (time.time() - t0), flush=True)
res.update({"orbits": len(classes), "classes_mod_L": nmodL, "vor0_vertices": vsum, "volume_sum": volsum,
            "n_factorial": factorial(n), "volume_identity": volsum == factorial(n),
            "max_r2": str(maxr2), "max_r2_float": float(maxr2), "vertices_at_max_r2": r2s[maxr2],
            "orbit_reps_at_max": sum(1 for v in classes.values() if v[2] == maxr2),
            "four_max_r2_le_36/5": 4 * maxr2 <= Fr(36, 5),
            "simplex_cells_volume_rechecked_det": nsimp,
            "cells_by_size": {str(k): bysize[k] for k in sorted(bysize)},
            "all_points_cospherical_exact": True, "keys_orbit_sizes_recomputed": True})
# short-vector list size (independent exact enumeration)
dd, U = ldl(G)
sv = enum_ball(dd, U, [Fr(0)] * n, Fr(36, 5))
res["short_vectors_36/5_nonzero"] = len(sv) - 1
sv4 = sum(1 for y, q in sv if q <= 4 * maxr2)
res["short_vectors_le_4maxr2_nonzero"] = sv4 - 1
res["seconds"] = round(time.time() - t0, 1)
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cheap_all.json"), "w"), indent=1)
