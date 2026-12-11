#!/usr/bin/env python3
"""review4/lemma (subagent L): exact evaluation of Bnd(delta, tau2) and U0 = 4 (max_l Bnd + tau2/12).

Inputs (exact): Rd2 = 8/3, Rs2 = 52/25 (read from the k12_holes.json type headers), tau2 = 73/20 (Schur complement,
checked by exact_inputs.py), delta_l^2 = dist(c_l, K12*)^2 = 2351/3600 for all three edges (exact_inputs.py).

Two independent evaluations:
 (I)  closed form (proved in LEMMA.md section C.4):  if Rd2 - Rs2 <= tau2, delta^2 < tau2, delta^2 <= 4 (Rd2 - Rs2) and
      Rd2 - delta^2/4 >= (Rd2 + Rs2)/2 + (Rd2 - Rs2)^2/(4 tau2), then Bnd = Rd2 - delta^2/4 + tau2/4 exactly, so
      U0 = 4 Rd2 - delta^2 + 4 tau2 / 3.  (No square roots.)
 (II) the SPEC14 partition bound with rational delta0 <= delta and rational a_k, using SPEC14's phi formula
      (an upper bound for Bnd; must also be <= 149/10).
Also: sensitivity (thresholds for Rd2, Rs2, delta^2) and a float scan (labelled) as a sanity check.
"""
import json, sys, math
from fractions import Fraction as F
from math import isqrt

Rd2 = F(8, 3)
RS2_LIST = {"52/25": F(52, 25), "56/27": F(56, 27)}
tau2 = F(73, 20)
d2 = F(2351, 3600)
U = F(149, 10)


def g(r, Rd2, Rs2):  # r rational >= 0
    return max(Rd2 - r * r, Rs2)


def phi_spec(A, B, tau2):
    """SPEC14's piecewise formula (outer branches conservative)."""
    D = B - A
    if D + tau2 < 0:
        return A
    if D - tau2 > 0:
        return B
    return A + (D + tau2) ** 2 / (4 * tau2)


def phi_exact(A, B, tau2):
    """max_{h in [0,tau]} min(A + h^2, B + (tau-h)^2), exact."""
    D = B - A
    if D + tau2 < 0:
        return B + tau2
    if D - tau2 > 0:
        return A + tau2
    return A + (D + tau2) ** 2 / (4 * tau2)


def closed_form(Rd2, Rs2, tau2, d2):
    conds = {
        "Rd2-Rs2<=tau2": Rd2 - Rs2 <= tau2,
        "d2<tau2": d2 < tau2,
        "d2<=4(Rd2-Rs2)": d2 <= 4 * (Rd2 - Rs2),
        "caseA>=caseB": Rd2 - d2 / 4 >= (Rd2 + Rs2) / 2 + (Rd2 - Rs2) ** 2 / (4 * tau2),
    }
    bnd = Rd2 - d2 / 4 + tau2 / 4
    caseB = (Rd2 + Rs2) / 2 + tau2 / 4 + (Rd2 - Rs2) ** 2 / (4 * tau2)
    return conds, bnd, caseB


def rational_sqrt_below(q, scale):
    """Largest p/scale with (p/scale)^2 <= q."""
    p = isqrt(q.numerator * scale * scale // q.denominator)
    while F(p, scale) ** 2 > q:
        p -= 1
    while F(p + 1, scale) ** 2 <= q:
        p += 1
    return F(p, scale)


def partition_bound(Rd2, Rs2, tau2, delta0, K, phi=phi_spec):
    a = [delta0 * k / K for k in range(K + 1)]
    best, arg = None, None
    for k in range(K):
        v = phi(g(a[k], Rd2, Rs2), g(delta0 - a[k + 1], Rd2, Rs2), tau2)
        if best is None or v > best:
            best, arg = v, k
    return best, arg


def U0_of(bnd):
    return 4 * (bnd + tau2 / 12)


def main():
    out = {}
    out["inputs"] = {"Rd2": str(Rd2), "tau2": str(tau2), "delta2_all_three_edges": str(d2), "U": str(U)}
    for name, Rs2 in RS2_LIST.items():
        conds, bnd, caseB = closed_form(Rd2, Rs2, tau2, d2)
        U0 = U0_of(bnd)
        assert U0 == 4 * Rd2 - d2 + 4 * tau2 / 3
        out[f"closed_form_Rs2={name}"] = {
            "conditions": conds, "Bnd": str(bnd), "Bnd_float": float(bnd),
            "caseB_value(upper bound off the middle region)": str(caseB), "caseB_float": float(caseB),
            "U0": str(U0), "U0_float": float(U0), "U0<=U": U0 <= U, "margin": str(U - U0), "margin_float": float(U - U0)}
    # (II) partition bound, Rs2 = 52/25 and 56/27, delta0 rational below delta
    delta0 = rational_sqrt_below(d2, 10 ** 6)
    out["delta0"] = str(delta0)
    out["delta0^2<=delta^2"] = delta0 ** 2 <= d2
    for name, Rs2 in RS2_LIST.items():
        for K in (64, 512, 4096):
            b, k = partition_bound(Rd2, Rs2, tau2, delta0, K)
            U0p = U0_of(b)
            out[f"partition_Rs2={name}_K={K}"] = {"Bnd_upper": str(b) if K <= 64 else f"{float(b):.12f} (exact value kept internally)",
                                                 "argmax_k": k, "U0_upper": float(U0p), "U0_upper_exact<=U": U0p <= U,
                                                 "margin_float": float(U - U0p)}
    # (III) sensitivity
    # Rd2 alone (Rs2, tau2, delta fixed; assume DH unchanged): U0 = 4 Rd2 - d2 + 4 tau2/3 <= U  iff Rd2 <= (U + d2 - 4 tau2/3)/4
    Rd2_max = (U + d2 - 4 * tau2 / 3) / 4
    out["sensitivity"] = {
        "Rd2_max_for_U0<=U (closed form regime)": str(Rd2_max), "Rd2_max_float": float(Rd2_max),
        "Rd2_headroom": str(Rd2_max - Rd2), "Rd2_headroom_float": float(Rd2_max - Rd2),
        "delta2_min_for_U0<=U": str(4 * Rd2 + 4 * tau2 / 3 - U), "delta2_min_float": float(4 * Rd2 + 4 * tau2 / 3 - U),
    }
    # Rs2 threshold: U0 does not depend on Rs2 while caseA >= caseB; the sup over the whole segment is
    # max(caseA, phi(Rd2, Rs2)) (when r_s := sqrt(Rd2-Rs2) < delta, caseB is attained at r1=0); U0 <= U iff both <= U/4 - tau2/12.
    target = U / 4 - tau2 / 12  # max Bnd allowed
    # phi(Rd2, Rs2) = Rd2 - x/2 + tau2/4 + x^2/(4 tau2), x = Rd2 - Rs2; solve = target for the smaller root x*
    # 1/(4tau2) x^2 - x/2 + (Rd2 + tau2/4 - target) = 0
    a_, b_, c_ = 1 / (4 * tau2), F(-1, 2), Rd2 + tau2 / 4 - target
    disc = b_ * b_ - 4 * a_ * c_
    xstar = (-b_ - math.sqrt(disc)) / (2 * a_)  # float, labelled
    # rigorous bracket by exact evaluation
    lo, hi = F(0), Rd2 - F(2)
    # find rational Rs2_hi where it fails and Rs2_lo where ok, bisection on exact Bnd(Rs2) via exact sup
    def bnd_exact_sup(Rs2):
        conds, cA, cB = closed_form(Rd2, Rs2, tau2, d2)
        # general exact sup over the segment (valid when Rd2-Rs2 <= tau2, d2 < tau2):
        #   middle region available iff d2/4 <= Rd2-Rs2 -> value cA; off-middle sup <= cB (= attained iff r_s < delta)
        vals = []
        if d2 / 4 <= Rd2 - Rs2:
            vals.append(cA)
        if Rd2 - Rs2 < d2:
            vals.append(cB)
        else:
            # r_s >= delta: every r <= delta is in the quadratic regime; caseA formula covers everything
            pass
        if not vals:
            vals.append(cB)
        return max(vals)
    s_lo, s_hi = F(2), Rd2
    for _ in range(60):
        mid = (s_lo + s_hi) / 2
        if U0_of(bnd_exact_sup(mid)) <= U:
            s_lo = mid
        else:
            s_hi = mid
    out["sensitivity"]["Rs2_max_for_U0<=U_float"] = float(s_lo)
    out["sensitivity"]["Rs2_max_quadratic_root_float"] = float(Rd2) - xstar
    out["sensitivity"]["Rs2_headroom_vs_52/25_float"] = float(s_lo) - 52 / 25
    # (IV) float scan of the segment (sanity, labelled float)
    scan = {}
    for name, Rs2 in RS2_LIST.items():
        dl = math.sqrt(d2)
        best = max(
            (lambda r1: (lambda A, B: (A + B) / 2 + float(tau2) / 4 + (A - B) ** 2 / (4 * float(tau2)))(
                max(float(Rd2) - r1 * r1, float(Rs2)), max(float(Rd2) - (dl - r1) ** 2, float(Rs2))))(dl * i / 200000)
            for i in range(200001))
        scan[name] = {"Bnd_float_scan": best, "U0_float_scan": 4 * (best + float(tau2) / 12)}
    out["float_scan(estimate)"] = scan
    s = json.dumps(out, indent=1)
    print(s)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(s + "\n")


if __name__ == "__main__":
    main()
