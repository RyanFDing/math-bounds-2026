#!/usr/bin/env python3
"""Negative tests for verify_claim11.py.

usage: python3 negtests.py CLAIM.json [--n 11] [--root DIR] [--only NAME,...]

Copies the four files referenced by the claim into a temporary directory (inside verify3/tests/_neg_tmp), runs the
verifier on the unmodified copy (must PASS) and on a series of single corruptions (each must FAIL, exit code 1).
Runs one verifier process at a time.
"""
import sys, os, json, copy, shutil, subprocess, argparse, time
from fractions import Fraction as F

here = os.path.dirname(os.path.abspath(__file__))
VER = os.path.join(os.path.dirname(here), "verify_claim11.py")

ap = argparse.ArgumentParser()
ap.add_argument("claim")
ap.add_argument("--n", type=int, default=11)
ap.add_argument("--root", default=None)
ap.add_argument("--only", default=None)
args = ap.parse_args()
n = args.n
claim_path = os.path.abspath(args.claim)
claim = json.load(open(claim_path))
root = args.root
if root is None:
    d = os.path.dirname(claim_path)
    while not os.path.exists(os.path.join(d, claim["lattice"])):
        d = os.path.dirname(d)
    root = d
orig = {k: json.load(open(os.path.join(root, claim[k]))) for k in ("lattice", "base_lattice", "base_covrad", "dcert")}
tmp = os.path.join(here, "_neg_tmp")


def qf(G, v):
    return sum(G[i][j] * v[i] * v[j] for i in range(n) for j in range(n))


G = [[F(str(x)) for x in r] for r in orig["lattice"]["gram"]]
dc = orig["dcert"]
Lw, U, cutoff = F(str(dc["Lw"])), F(str(dc["U"])), F(str(dc["cutoff"]))
R2 = F(str(orig["base_covrad"]["R2_upper"]))
# t2 = det G / det G[:n-1,:n-1]: last pivot of exact elimination
M = [r[:] for r in G]
for k in range(n):
    for i in range(k + 1, n):
        f = M[i][k] / M[k][k]
        for j in range(k, n):
            M[i][j] -= f * M[k][j]
t2 = M[n - 1][n - 1]
U11 = 4 * R2 + t2


def bound(ce):
    v = ce["v"]
    w = [F(0)] * n
    beta = F(0)
    for h, mu in ce["mu"]:
        mu = F(str(mu))
        for i in range(n):
            w[i] += mu * h[i]
        beta += mu * qf(G, h) / 2
    Gv = [sum(G[i][j] * v[j] for j in range(n)) for i in range(n)]
    s = sum(w[i] * Gv[i] for i in range(n)) / 2 - beta
    return 4 * s * s / qf(G, w)


t0 = time.time()
bounds = [bound(ce) for ce in dc["certs"]]
itight = min(range(len(bounds)), key=lambda i: bounds[i])
ishort = min(range(len(dc["certs"])), key=lambda i: qf(G, dc["certs"][i]["v"]))
print(f"[negtests] {len(bounds)} certs; tightest #{itight} bound {float(bounds[itight]):.10g}; shortest v #{ishort}; "
      f"U11={float(U11):.10g} ({time.time() - t0:.0f}s)", flush=True)


def S(x):
    return str(x)


def bump_gram(Gm, i, j, d):
    Gm = copy.deepcopy(Gm)
    Gm[i][j] = S(F(str(Gm[i][j])) + d)
    if i != j:
        Gm[j][i] = S(F(str(Gm[j][i])) + d)
    return Gm


def mut(name):
    """returns dict of modified objects (keys as in orig, plus 'claim')."""
    L = copy.deepcopy(orig["lattice"]); B = copy.deepcopy(orig["base_lattice"])
    C = copy.deepcopy(orig["base_covrad"]); D = copy.deepcopy(orig["dcert"])
    cl = {"colours": claim["colours"], "n": claim["n"], "lattice": "lattice.json", "base_lattice": "base.json",
          "base_covrad": "covrad.json", "dcert": "dcert.json"}
    T = D["certs"][itight]
    if name == "control":
        pass
    elif name == "mu_negative":
        D["certs"][0]["mu"][0][1] = S(-F(str(D["certs"][0]["mu"][0][1])) - 1)
    elif name == "mu_tight_scaled":      # tightest certificate: scale its largest mu by 1000
        k = max(range(len(T["mu"])), key=lambda k: F(str(T["mu"][k][1])))
        T["mu"][k][1] = S(F(str(T["mu"][k][1])) * 1000)
    elif name == "mu_tight_zero":        # tightest certificate: all mu zero
        for it in T["mu"]:
            it[1] = "0"
    elif name == "h_negated":            # tightest certificate: one h replaced by -h
        T["mu"][0][0] = [-x for x in T["mu"][0][0]]
    elif name == "delete_first_cert":
        del D["certs"][0]
    elif name == "delete_shortest_cert":
        del D["certs"][ishort]
    elif name == "delete_tightest_cert":
        del D["certs"][itight]
    elif name == "v_not_in_G":           # tightest certificate's v replaced by a lattice vector outside G
        T["v"] = [1] + [0] * (n - 1)
    elif name == "U_eq_Lw":
        D["U"] = D["Lw"]
    elif name == "U_below_U11":
        D["U"] = S(U11 - F(1, 10 ** 12))
    elif name == "Lw_eq_U":
        D["Lw"] = D["U"]
    elif name == "Lw_above_tightest":
        D["Lw"] = S(bounds[itight] + F(1, 10 ** 12))
    elif name == "cutoff_too_small":
        D["cutoff"] = S(Lw + U)
    elif name == "cutoff_doubled":       # more vectors would need certificates
        D["cutoff"] = S(2 * cutoff)
    elif name == "gram_offdiag_both":    # G11[0][1] (=G11[1][0]) changed in lattice and dcert consistently
        L["gram"] = bump_gram(L["gram"], 0, 1, F(1, 1000)); D["gram"] = copy.deepcopy(L["gram"])
    elif name == "gram_last_both":       # G11[n-1][n-1] += 1 in lattice and dcert consistently (t2 grows)
        L["gram"] = bump_gram(L["gram"], n - 1, n - 1, F(1)); D["gram"] = copy.deepcopy(L["gram"])
    elif name == "gram_asym":            # one entry only (asymmetric), both files
        g = copy.deepcopy(L["gram"]); g[0][n - 1] = S(F(str(g[0][n - 1])) + F(1, 1000))
        L["gram"] = g; D["gram"] = copy.deepcopy(g)
    elif name == "gram_dcert_only":
        D["gram"] = bump_gram(D["gram"], 0, n - 1, F(1, 1000))
    elif name == "base_gram":
        B["gram"] = bump_gram(B["gram"], 0, 0, F(1, 1000))
    elif name == "covrad_gram":
        C["gram"] = bump_gram(C["gram"], 0, 1, F(1, 1000))
    elif name == "covrad_R2_up":         # larger R2_upper -> U11 > U (unless U has slack)
        C["R2_upper"] = S(F(str(C["R2_upper"])) + (U - U11) / 4 + F(1, 10 ** 9))
    elif name == "sub_last_row_both":    # (0..0,m) -> (0..0,m+1) in lattice and dcert: det changes
        L["sub"][n - 1][n - 1] += 1; D["sub"] = copy.deepcopy(L["sub"])
    elif name == "sub_shear_both":       # row n-1 += e_1: same det, different sublattice
        L["sub"][n - 1][0] += 1; D["sub"] = copy.deepcopy(L["sub"])
    elif name == "sub_dcert_only":
        D["sub"][0][0] += 1
    elif name == "colours":
        cl["colours"] = claim["colours"] - 1
    else:
        raise SystemExit("unknown mutation " + name)
    return {"lattice.json": L, "base.json": B, "covrad.json": C, "dcert.json": D, "claim.json": cl}


NAMES = ["control", "mu_negative", "mu_tight_scaled", "mu_tight_zero", "h_negated", "delete_first_cert",
         "delete_shortest_cert", "delete_tightest_cert", "v_not_in_G", "U_eq_Lw", "U_below_U11", "Lw_eq_U",
         "Lw_above_tightest", "cutoff_too_small", "cutoff_doubled", "gram_offdiag_both", "gram_last_both", "gram_asym",
         "gram_dcert_only", "base_gram", "covrad_gram", "covrad_R2_up", "sub_last_row_both", "sub_shear_both",
         "sub_dcert_only", "colours"]
if args.only:
    NAMES = args.only.split(",")
INFO = {"mu_tight_scaled"}
summary = []
for name in NAMES:
    if os.path.isdir(tmp):
        shutil.rmtree(tmp)
    os.makedirs(tmp)
    for fn, obj in mut(name).items():
        json.dump(obj, open(os.path.join(tmp, fn), "w"))
    t0 = time.time()
    p = subprocess.run([sys.executable, VER, os.path.join(tmp, "claim.json"), "--n", str(n), "--root", tmp],
                       capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    fails = [l.split("]", 1)[1].split(":")[0].strip() for l in p.stdout.splitlines() if l.startswith("[FAIL]")]
    # mu_tight_scaled is informational: a rescaled multiplier can still give a valid certificate (any mu >= 0 is
    # admissible), so PASS is legitimate when the bound stays >= Lw.  All other corruptions must FAIL.
    expect = 0 if name == "control" else (None if name in INFO else 1)
    ok = p.returncode == expect if expect is not None else p.returncode in (0, 1)
    summary.append((name, ok))
    print(f"{'OK ' if ok else 'BAD'} {name:22s} exit={p.returncode} (expected {expect}) {time.time() - t0:6.1f}s "
          f"failed items: {fails}" + (f"\n{p.stderr[-2000:]}" if p.returncode not in (0, 1) else ""), flush=True)
shutil.rmtree(tmp, ignore_errors=True)
print(f"[negtests] {sum(ok for _, ok in summary)}/{len(summary)} behaved as expected")
sys.exit(0 if all(ok for _, ok in summary) else 1)
