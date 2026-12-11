#!/usr/bin/env python3
"""FLOAT ESTIMATE ONLY: covering-radius probes of L14 at the configuration that is extremal for the Lemma C/D bound:
K-part Y = d1 + (c13 - x*)/2 (d1 deep, d1 - x* deep, x* the nearest point of K12* to c13), layer part = centroid of the
Delaunay triangle {0, u, u+v}. Records dist^2 at the start and after local ascent."""
import json, sys, numpy as np
from fractions import Fraction as F
sys.path.insert(0, "/home/user/idea-loop/review4/lemma")
from covrad_estimate import Lattice, ascend, ROOT
from exact_inputs import mat_inv, matvec
lat = json.load(open(f"{ROOT}/lattice14.json")); holes = json.load(open(f"{ROOT}/k12_holes.json"))
G = [[F(x) for x in r] for r in lat["gram"]]; G12 = [r[:12] for r in G[:12]]
L = Lattice(G)
Tinv = np.linalg.inv(L.T)          # original basis = Tinv @ reduced basis
Borig = Tinv @ L.B                 # rows: original basis vectors in the Cartesian frame of L
c13 = np.array([float(F(x)) for x in lat["c13"]]); c14 = np.array([float(F(x)) for x in lat["c14"]])
m = [-1, 1, -1, 0, 0, 0, 1, 0, 1, 0, 0, 0]           # from exact_inputs.py (b13 minimiser)
xs = np.array([float(v) for v in matvec(mat_inv(G12), [F(a) for a in m])])
deep = [np.array(r, float) / 3 for r in holes["types"][0]["centres"]]
cls = {tuple(np.round(3 * d).astype(int) % 3) for d in deep}
N = int(sys.argv[1]) if len(sys.argv) > 1 else 30
rng = np.random.default_rng(7)
out = []
for d1 in deep:
    if tuple(np.round(3 * (d1 - xs)).astype(int) % 3) not in cls:
        continue
    Y = d1 + (c13 - xs) / 2
    a = Y - (2 / 3) * c13 - (1 / 3) * c14
    coords = np.concatenate([a, [2 / 3, 1 / 3]])
    x = coords @ Borig
    d0 = L.dist2(x)
    xa, d2 = ascend(L, x, rng)
    out.append((d0, d2))
    print(f"start dist2 {d0:.6f}  after ascent {d2:.6f}", flush=True)
    if len(out) >= N:
        break
print("max start", max(o[0] for o in out), "max after ascent", max(o[1] for o in out), "U0/4", 53569 / 14400)
json.dump({"note": "FLOAT ESTIMATE ONLY", "pairs": out}, open(sys.argv[2] if len(sys.argv) > 2 else "/dev/null", "w"))
