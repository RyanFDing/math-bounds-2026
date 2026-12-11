#!/usr/bin/env python3
"""Side check (not the Delaunay certificate; exact): for each deep and shallow centre z listed in k12_holes.json,
dist(z, K12)^2 (exact Fincke-Pohst, Gram G12) equals the listed r2, and the number of lattice points at that distance."""
import json, sys
from fractions import Fraction as F
sys.path.insert(0, "/home/user/idea-loop/review4/lemma")
from exact_inputs import fincke_pohst
holes = json.load(open("/home/user/idea-loop/r12/records/chi14/k12_holes.json"))
G12 = [[F(x) for x in r] for r in holes["gram"]]
for t in holes["types"]:
    if "centres" not in t:
        continue
    r2 = F(t["r2"]); den = t["den"]; bad = 0; counts = {}
    for a in t["centres"]:
        z = [F(x, den) for x in a]
        sols, _ = fincke_pohst(G12, z, r2)
        mn = sols[0][0]
        k = sum(1 for v, _ in sols if v == mn)
        if mn != r2:
            bad += 1
        counts[k] = counts.get(k, 0) + 1
    print(t["name"], "r2", r2, "centres", len(t["centres"]), "dist2 != r2:", bad, "vertex-count histogram", counts, flush=True)
