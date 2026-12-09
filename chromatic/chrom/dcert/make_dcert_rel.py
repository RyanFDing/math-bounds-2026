#!/usr/bin/env python3
"""Produce the separation certificate (FORMATS.md part 2) for L10 / G10 (index 28812).
For every nonzero v in G10 with |v|^2 < cutoff (one of +-v): solve min |x - v/2|^2 over P_H = {x: 2x.h <= h.h, h in H}
(H = all L10 vectors with 0 < |h|^2 <= 6, a superset of the Voronoi-relevant vectors, so P_H is the Voronoi cell),
take the KKT multipliers mu_h, rationalise, and check exactly t = w.(v/2) - beta > 0, (2t)^2 >= Lw |w|^2.
Variant (geo2): H = all Voronoi-relevant vectors (covrad.relevant_vectors, exact). Usage: make_dcert_rel.py ../lattice_28812.json U Lw cutoff out.json"""
import sys, json, itertools, numpy as np, cvxpy as cp
from fractions import Fraction as F
L = json.load(open(sys.argv[1])); n = L["n"]
G = [[F(x) for x in r] for r in (json.loads(L["gram"].replace("'", '"')) if isinstance(L["gram"], str) else L["gram"])]
S = L["sub"]; U = F(sys.argv[2]); Lw = F(sys.argv[3]); cutoff = F(sys.argv[4])
Gf = np.array([[float(x) for x in r] for r in G]); C = np.linalg.cholesky(Gf)   # G = C C^T ; x_euclid = C^T c
def ip(a, b): return sum(a[i]*G[i][j]*b[j] for i in range(n) for j in range(n) if a[i] and b[j])
def enum(Gm, bound):     # all nonzero integer c with c^T Gm c <= bound (float Fincke-Pohst with margin), exact filter later
    Q = np.linalg.cholesky(Gm).T   # Gm = Q^T Q, Q upper
    m = Gm.shape[0]; out = []; c = [0]*m
    def rec(k, rem):
        # coordinate k, given c[k+1:]
        s = sum(Q[k, j]*c[j] for j in range(k+1, m))
        r = np.sqrt(max(rem, 0))/Q[k, k]; ctr = -s/Q[k, k]
        for ck in range(int(np.ceil(ctr - r - 1e-9)), int(np.floor(ctr + r + 1e-9))+1):
            c[k] = ck; val = (Q[k, k]*ck + s)**2
            if k == 0: out.append(list(c))
            else: rec(k-1, rem - val + 1e-9)
        c[k] = 0
    rec(m-1, bound + 1e-6)
    return [v for v in out if any(v)]
# H
sys.path.insert(0, "covrad"); import covrad; from gmpy2 import mpq
Hs = [list(map(int, h)) for h in covrad.relevant_vectors([[mpq(x.numerator, x.denominator) for x in r] for r in G], None)["rel"]]
print("H size", len(Hs), flush=True)
# G10 vectors
Sm = np.array(S, dtype=float); Gs = Sm @ Gf @ Sm.T
coeffs = enum(Gs, float(cutoff))
vs = []; seen = set()
for a in coeffs:
    v = [sum(a[k]*S[k][i] for k in range(n)) for i in range(n)]
    if ip(v, v) >= cutoff: continue
    t = tuple(v); 
    if tuple(-x for x in v) in seen: continue
    seen.add(t); vs.append(v)
print("G10 vectors (up to sign) with |v|^2 < cutoff:", len(vs), flush=True)
Hm = np.array(Hs, dtype=float); HE = Hm @ C          # rows: euclid coords of h  (x_e = C^T c -> h_e = C^T h, row form h C)
hh = np.einsum('ij,jk,ik->i', Hm, Gf, Hm)
certs = []; worst = None
for v in vs:
    p = (np.array(v, float) @ C)/2
    x = cp.Variable(n)
    cons = [2*HE @ x <= hh]
    prob = cp.Problem(cp.Minimize(cp.sum_squares(x - p)), cons)
    prob.solve(solver=cp.CLARABEL)
    lam = np.maximum(cons[0].dual_value, 0)
    act = np.nonzero(lam > 1e-9*lam.max())[0]
    mu = [(Hs[i], F(float(lam[i]/lam.max())).limit_denominator(10**8)) for i in act]
    w = [sum(m*h[i] for h, m in mu) for i in range(n)]
    beta = sum(m*F(ip(h, h), 2) for h, m in mu)
    t = ip(w, [F(x, 2) for x in v]) - beta
    ok = t > 0 and (2*t)**2 >= Lw*ip(w, w)
    ratio = float((2*t)**2/ip(w, w)) if t > 0 else -1
    if worst is None or ratio < worst[0]: worst = (ratio, v)
    if not ok: print("FAIL", v, ratio, flush=True)
    certs.append({"v": v, "mu": [[h, f"{m.numerator}/{m.denominator}"] for h, m in mu]})
print("certified D^2 lower bound min over v:", worst, flush=True)
json.dump({"n": n, "gram": [[f"{x.numerator}/{x.denominator}" for x in r] for r in G], "sub": S, "index": int(L.get("index") or 0),
           "U": f"{U.numerator}/{U.denominator}", "Lw": f"{Lw.numerator}/{Lw.denominator}", "cutoff": f"{cutoff.numerator}/{cutoff.denominator}",
           "certs": certs}, open(sys.argv[5], "w"))
