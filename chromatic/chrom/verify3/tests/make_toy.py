#!/usr/bin/env python3
"""Build a toy instance in the claim format: L3 = A2 laminated (b3 = (c, t)), G = (index-7 hexagonal sublattice of A2)
+ Z m b3 (default: index-13 base sublattice).  Certificates are generated numerically (SLSQP nearest point of the Voronoi cell + NNLS multipliers, then
rationalised); the verifier checks them exactly.  Writes toy_*.json into this directory.

usage: python3 make_toy.py [t2] [m] [Lw|-] [7|13] [cutoff] [outsubdir]
"""
import sys, os, json, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize, nnls

here = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 6:
    here = os.path.join(here, sys.argv[6]); os.makedirs(here, exist_ok=True)
t2 = F(sys.argv[1]) if len(sys.argv) > 1 else F(4)
m = int(sys.argv[2]) if len(sys.argv) > 2 else 2
LwArg = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else None
k7 = (sys.argv[4] == "7") if len(sys.argv) > 4 else False
CUT = F(sys.argv[5]) if len(sys.argv) > 5 else None   # optional larger cutoff (more certificates)

G2 = [[F(2), F(1)], [F(1), F(2)]]           # A2, min norm 2, R^2 = 2/3
R2 = F(2, 3)
c = [F(1, 3), F(1, 3)]                       # offset of the second layer (a deep hole)
g = [sum(G2[i][j] * c[j] for j in range(2)) for i in range(2)]
q = t2 + sum(c[i] * g[i] for i in range(2))
G3 = [[G2[0][0], G2[0][1], g[0]], [G2[1][0], G2[1][1], g[1]], [g[0], g[1], q]]
bsub = [[2, 1], [-1, 3]] if k7 else [[3, 1], [-1, 4]]   # hexagonal sublattices of A2 of index 7 / 13
bidx = 7 if k7 else 13
sub = [bsub[0] + [0], bsub[1] + [0], [0, 0, m]]
idx = bidx * m
U11 = 4 * R2 + t2
Gf = np.array([[float(x) for x in r] for r in G3])


def nrm(v):
    v = np.asarray(v, float)
    return v @ Gf @ v


# halfspaces: all short lattice vectors (any lattice vector gives a valid halfspace containing V)
H = [h for h in itertools.product(range(-4, 5), repeat=3) if any(h) and nrm(h) <= 4 * float(U11) + 1]


def nearest(x):
    cons = [{"type": "ineq", "fun": (lambda y, h=np.array(h, float): nrm(h) - 2 * (y @ Gf @ h))} for h in H]
    best = None
    for start in [np.zeros(3)]:
        r = minimize(lambda y: nrm(y - x), start, constraints=cons, method="SLSQP", options={"ftol": 1e-15, "maxiter": 500})
        if best is None or r.fun < best.fun:
            best = r
    return best.x


def cert(v):
    x = np.array(v, float) / 2
    p = nearest(x)
    act = [h for h in H if abs(nrm(h) - 2 * (p @ Gf @ np.array(h, float))) < 1e-6]
    A = np.array(act, float).T
    mu, _ = nnls(A, x - p)
    out = []
    for h, mval in zip(act, mu):
        if mval > 1e-12:
            out.append([list(h), str(F(mval).limit_denominator(10 ** 6))])
    return out, 4 * nrm(x - p)


def gen():
    cut_lw = None
    vecs = []
    S = np.array(sub, float)
    for a in itertools.product(range(-6, 7), repeat=3):
        if not any(a):
            continue
        v = (np.array(a) @ S).astype(int)
        vecs.append(tuple(int(z) for z in v))
    certs, D2s = [], []
    # decide Lw: midpoint between U11 and the true minimum D^2 over short vectors (rounded rational)
    pre = sorted(set(max(v, tuple(-z for z in v)) for v in vecs if nrm(v) < max(60, float(CUT or 0) + 1)), key=nrm)
    data = []
    for v in pre:
        mu, d2 = cert(v)
        data.append((v, mu, d2))
    trueminD2 = min(d for _, _, d in data)
    U = U11
    Lw = F(LwArg) if LwArg else F((float(U) + trueminD2) / 2).limit_denominator(1000)
    # cutoff = smallest "nice" rational >= (sqrt Lw + sqrt U)^2
    cutoff = F(int((float(Lw) ** .5 + float(U) ** .5) ** 2) + 1)
    if CUT is not None and CUT > cutoff:
        cutoff = CUT
    certs = [{"v": list(v), "mu": mu} for v, mu, d2 in data if nrm(v) < float(cutoff)]
    Gq = [[F(x) for x in r] for r in G3]
    npairs = len(set(max(v, tuple(-z for z in v)) for v in vecs
                     if sum(Gq[i][j] * v[i] * v[j] for i in range(3) for j in range(3)) < cutoff))
    print(f"brute force (box |a_i|<=6, exact norms): {npairs} +-pairs with v.v < cutoff")
    print(f"t2={t2} m={m} U={float(U):.5f} Lw={float(Lw):.5f} true min D^2={trueminD2:.5f} cutoff={cutoff} certs={len(certs)}")
    S2 = lambda M: [[str(x) for x in r] for r in M]
    json.dump({"n": 3, "gram": S2(G3), "sub": sub, "index": idx}, open(os.path.join(here, "toy_lattice.json"), "w"))
    json.dump({"n": 2, "gram": S2(G2), "sub": bsub, "index": bidx}, open(os.path.join(here, "toy_base.json"), "w"))
    facets = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]]
    verts = [(3, 1, 1), (3, -1, -1), (3, 2, -1), (3, -2, 1), (3, 1, -2), (3, -1, 2)]
    open(os.path.join(here, "toy_covrad.vertices.txt"), "w").write("".join(" ".join(map(str, t)) + "\n" for t in verts))
    json.dump({"n": 2, "gram": S2(G2), "facets": facets, "facet_vectors": facets, "vertices_file": "toy_covrad.vertices.txt", "R2_upper": str(R2)},
              open(os.path.join(here, "toy_covrad.json"), "w"))
    json.dump({"n": 3, "gram": S2(G3), "sub": sub, "index": idx, "U": str(U), "Lw": str(Lw), "cutoff": str(cutoff),
               "certs": certs}, open(os.path.join(here, "toy_dcert.json"), "w"))
    json.dump({"colours": idx, "n": 3, "lattice": "toy_lattice.json", "base_lattice": "toy_base.json",
               "base_covrad": "toy_covrad.json", "dcert": "toy_dcert.json"}, open(os.path.join(here, "toy_claim.json"), "w"))


gen()
