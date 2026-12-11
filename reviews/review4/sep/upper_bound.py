"""Item 6 (not load-bearing): rigorous UPPER bounds on D(v)^2 = 4 dist(v/2, V)^2.

For a rational point x (lattice coords) we certify x in V exactly: x in V  <=>  no lattice point p with |x - p|^2 < |x|^2.
We enumerate (exactly, CVP with offset) all p with |x-p|^2 <= |x|^2; if some violate, replace x by lam*x with
lam = min_p p.p / (2 x.p) over the violators (lam*x in V since violators of lam*x are among violators of x, and
0 in V).  Then D(v)^2 <= 4 |v/2 - lam x|^2 exactly.
x itself is found by a float projection of v/2 onto V (Hildreth's dual coordinate ascent on a working set of
half-spaces 2x.p <= p.p, working set grown from exact near-point enumerations).  Floats only choose x.
"""
import json
import sys
import time
from fractions import Fraction as F

import numpy as np

from common import load
from enum_b import udu, cvp_all

SCR = "/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/"

dc = load("dcert14.json")
G = [[F(x) for x in r] for r in dc["gram"]]
n = 14
Gf = np.array([[float(x) for x in r] for r in G])
Lc = np.linalg.cholesky(Gf)  # G = Lc Lc^T ; Euclidean coords e = Lc^T c
M, E = udu(G)


def bil(x, y):
    return sum((G[i][j] * x[i] * y[j] for i in range(n) if x[i] for j in range(n) if y[j]), F(0))


def near(xq, r2):
    """exact: all lattice p with |p - xq|^2 <= r2."""
    return cvp_all(M, E, [-t for t in xq], r2)


def hildreth(y, P, sweeps=20000, tol=1e-13):
    """Project y (lattice coords, float) onto {x : 2 x.p <= p.p, p in P} in the G metric."""
    ye = Lc.T @ y
    A = np.array([2 * (Lc.T @ np.array(p, float)) for p in P])
    b = np.array([float(bil(p, p)) for p in P])
    an = (A * A).sum(1)
    lam = np.zeros(len(P))
    x = ye.copy()
    for s in range(sweeps):
        mx = 0.0
        for i in range(len(P)):
            viol = (A[i] @ x - b[i]) / an[i]
            d = max(-lam[i], viol)
            if d != 0.0:
                lam[i] += d
                x -= d * A[i]
                mx = max(mx, abs(d))
        if mx < tol:
            break
    return np.linalg.solve(Lc.T, x), lam


def upper(v, P0, verbose=False):
    y = np.array(v, float) / 2
    P = [tuple(p) for p in P0 if any(p)]
    Pset = set(P)
    for it in range(30):
        xc, lam = hildreth(y, list(P))
        xq = [F(t).limit_denominator(10 ** 9) for t in xc]
        nx = bil(xq, xq)
        # near points with small margin to grow the working set
        cand = near(xq, nx * F(11, 10))
        new = [tuple(p) for p in cand if any(p) and tuple(p) not in Pset]
        viol = [p for p in cand if any(p) and bil([xq[i] - p[i] for i in range(n)], [xq[i] - p[i] for i in range(n)]) < nx]
        if verbose:
            print("   it", it, "|P|", len(P), "new", len(new), "violators", len(viol))
        if not new:
            break
        for p in new:
            Pset.add(p)
            P.append(p)
    # exact certification
    cand = near(xq, nx)
    lam_s = F(1)
    for p in cand:
        if not any(p):
            continue
        d = [xq[i] - p[i] for i in range(n)]
        if bil(d, d) < nx:
            xp = bil(xq, p)
            lam_s = min(lam_s, bil(p, p) / (2 * xp))
    x2 = [lam_s * t for t in xq]
    # re-verify x2 in V exactly
    n2 = bil(x2, x2)
    for p in near(x2, n2):
        d = [x2[i] - p[i] for i in range(n)]
        assert bil(d, d) >= n2
    d = [F(v[i], 2) - x2[i] for i in range(n)]
    ub = 4 * bil(d, d)
    return ub, lam_s, x2


def main():
    t0 = time.time()
    R = json.load(open(SCR + "dcert_ratios.json"))
    ratios = {i: F(r) for r, i in R["ratios"]}
    certs = dc["certs"]
    # (i) horizontal norm-36 vector v = 3u: x = u/2 gives D^2 <= 4|u|^2 = 16; certify u/2 in V exactly
    out = {}
    hor36 = [i for i, e in enumerate(certs) if e["v"][12] == 0 and e["v"][13] == 0 and bil(e["v"], e["v"]) == 36]
    allok = True
    for i in hor36:
        v = certs[i]["v"]
        u = [t // 3 for t in v]
        x = [F(t, 2) for t in u]
        nx = bil(x, x)
        inV = all(bil([x[k] - p[k] for k in range(n)], [x[k] - p[k] for k in range(n)]) >= nx for p in near(x, nx))
        allok &= inV and ratios[i] == 16
    print("[6] horizontal norm-36 entries:", len(hor36), "; u/2 in V exactly for all and cert ratio == 16 for all:", allok,
          " => D(3u)^2 = 16 exactly for every norm-36 vector")
    # (ii) layer vectors and the norm-54 horizontal argmin: projection method
    layer = [i for i, e in enumerate(certs) if not (e["v"][12] == 0 and e["v"][13] == 0)]
    hor54 = [i for i, e in enumerate(certs) if e["v"][12] == 0 and e["v"][13] == 0 and bil(e["v"], e["v"]) == 54]
    targets = sorted(layer, key=lambda i: ratios[i])
    which = sys.argv[1] if len(sys.argv) > 1 else "few"
    if which == "few":
        targets = targets[:5]
    hor54_min = min(hor54, key=lambda i: ratios[i])
    targets = targets + [hor54_min]
    res = []
    for i in targets:
        v = certs[i]["v"]
        P0 = [h for h, m in certs[i]["mu"]]
        ub, lam_s, x2 = upper(v, P0)
        lb = ratios[i]
        res.append((i, v, lb, ub))
        print("  entry %4d v=%s  cert LB %.6f  exact UB %s ~ %.6f  gap %.2e (lam=%s)" % (
            i, v, float(lb), "p/q" if ub.denominator > 10 ** 6 else ub, float(ub), float(ub - lb),
            "1" if lam_s == 1 else "%.12f" % float(lam_s)))
    best = min(res, key=lambda r: r[3])
    print("[6] smallest exact upper bound found among targets: %.9f at v=%s ; global certified LB min %.9f" % (
        float(best[3]), best[1], float(min(ratios.values()))))
    print("[6] => true min over Gamma14 of D(v)^2 lies in [%.9f, %.9f]; Lw = 15.4 ; U = 14.9" % (
        float(min(ratios.values())), float(min(best[3], 16))))
    json.dump([[i, v, str(lb), str(ub)] for i, v, lb, ub in res], open(SCR + "upper_%s.json" % which, "w"))
    print("time", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
