#!/usr/bin/env python3
"""Exact side information (not load-bearing): classes of DH - DH in K12*/K12, and dist(c_l, DH - DH)^2 versus
dist(c_l, K12*)^2 (how much the K12* relaxation in SPEC14 loses). Exact Fincke-Pohst on Gram G12."""
import json, sys
from fractions import Fraction as F
sys.path.insert(0, "/home/user/idea-loop/review4/lemma")
from exact_inputs import fincke_pohst, mat_inv, matvec
R = "/home/user/idea-loop/r12/records/chi14"
lat = json.load(open(f"{R}/lattice14.json")); holes = json.load(open(f"{R}/k12_holes.json"))
G = [[F(x) for x in r] for r in lat["gram"]]; G12 = [r[:12] for r in G[:12]]
deep = next(t for t in holes["types"] if t["name"] == "deep")
Z = [tuple(a % 3 for a in row) for row in deep["centres"]]  # den 3: class of z mod K12 = 3z mod 3
diffs = {tuple((a - b) % 3 for a, b in zip(z1, z2)) for z1 in Z for z2 in Z}
print("deep classes", len(set(Z)), "classes in DH-DH (incl. 0):", len(diffs), "of |K12*/K12| = 729")
c13 = [F(x) for x in lat["c13"]]; c14 = [F(x) for x in lat["c14"]]
res = {}
for name, c in (("b13", c13), ("b14", c14), ("b13+b14", [a + b for a, b in zip(c13, c14)])):
    best = None
    # exact min over classes w in DH-DH of dist(c - w, K12)^2; enumerate with radius 1 (> 2351/3600) and filter
    for w in diffs:
        t = [ci - F(wi, 3) for ci, wi in zip(c, w)]
        sols, _ = fincke_pohst(G12, t, F(1))
        if sols and (best is None or sols[0][0] < best):
            best = sols[0][0]
    res[name] = best
    print(name, "dist2(c, DH-DH) =", best, float(best) if best is not None else None, flush=True)
