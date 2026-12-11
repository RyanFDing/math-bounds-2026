"""Item 5: exact check of every certificate in dcert14.json (FORMATS.md part 2) against the independently
enumerated vector set (enum_a.json == enum_b.json).

check(dc, vectors, G) -> (ok, report dict).  Used by negcontrols.py as well.
"""
import json
import sys
from collections import Counter
from fractions import Fraction as F

from common import load

SCR = "/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/"


def in_gamma(S, v):
    """v in row-lattice of S <=> x = v S^{-1} integral (exact Gauss-Jordan)."""
    n = len(S)
    # solve x S = v  <=>  S^T x^T = v^T
    M = [[F(S[j][i]) for j in range(n)] + [F(v[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(n + 1)]
    return all(M[i][n].denominator == 1 for i in range(n))


def bil(G, x, y):
    n = len(x)
    s = F(0)
    for i in range(n):
        if x[i]:
            s += x[i] * sum((G[i][j] * y[j] for j in range(n) if y[j]), F(0))
    return s


def check(dc, vectors, G, verbose=True):
    rep = {"errors": []}
    err = rep["errors"]
    n = dc["n"]
    S = dc["sub"]
    Lw = F(dc["Lw"])
    U = F(dc["U"])
    cut = F(dc["cutoff"])
    # global conditions
    if not Lw > U:
        err.append("Lw <= U")
    A = cut - Lw - U
    if not (A >= 0 and A * A >= 4 * Lw * U):
        err.append("cutoff < (sqrt Lw + sqrt U)^2")
    seen = {}
    ratios = []
    nbad = 0
    for idx, e in enumerate(dc["certs"]):
        v = e["v"]
        if len(v) != n or not all(isinstance(x, int) for x in v):
            err.append("entry %d: v not an integer %d-vector" % (idx, n)); nbad += 1; continue
        if not any(v):
            err.append("entry %d: v = 0" % idx); nbad += 1; continue
        if not in_gamma(S, v):
            err.append("entry %d: v not in Gamma14" % idx); nbad += 1; continue
        key = tuple(v)
        nkey = tuple(-x for x in v)
        if key in seen or nkey in seen:
            err.append("entry %d: duplicate of entry %d (v or -v)" % (idx, seen.get(key, seen.get(nkey))))
        seen[key] = idx
        w = [F(0)] * n
        beta = F(0)
        good = True
        if not e["mu"]:
            err.append("entry %d: empty mu" % idx); nbad += 1; continue
        for h, m in e["mu"]:
            if len(h) != n or not all(isinstance(x, int) for x in h):
                err.append("entry %d: h not an integer vector (not a lattice vector of L14)" % idx); good = False; break
            m = F(m)
            if m < 0:
                err.append("entry %d: mu < 0" % idx); good = False; break
            for i in range(n):
                w[i] += m * h[i]
            beta += m * bil(G, h, h) / 2
        if not good:
            nbad += 1; continue
        ww = bil(G, w, w)
        t = bil(G, w, v) / 2 - beta
        if not t > 0:
            err.append("entry %d: t <= 0 (t = %s)" % (idx, t)); nbad += 1; continue
        if not (2 * t) ** 2 >= Lw * ww:
            err.append("entry %d: (2t)^2 < Lw w.w  (ratio %s)" % (idx, (2 * t) ** 2 / ww)); nbad += 1; continue
        ratios.append(((2 * t) ** 2 / ww, idx))
    # coverage
    vs = set(tuple(v) for v in vectors)
    missing = [v for v in vs if v not in seen and tuple(-x for x in v) not in seen]
    extras = [k for k in seen if k not in vs]
    # count up to sign
    pairs = set(min(v, tuple(-x for x in v)) for v in vs)
    if missing:
        err.append("%d enumerated vectors (incl. signs) have no entry for v or -v" % len(missing))
    rep.update(n_entries=len(dc["certs"]), n_bad=nbad, n_vectors=len(vs), n_pairs=len(pairs),
               n_missing=len(missing), n_extras=len(extras), extras=[list(x) for x in extras[:5]])
    if ratios:
        mn = min(r for r, _ in ratios)
        rep["min_ratio"] = mn
        rep["argmin"] = [dc["certs"][i]["v"] for r, i in ratios if r == mn]
        rep["ratios"] = ratios
    ok = not err
    if verbose:
        print("entries:", rep["n_entries"], " bad:", nbad, " enumerated vectors:", len(vs), " (+-pairs:", len(pairs),
              ") missing:", len(missing), " extras:", len(extras))
        for x in err[:10]:
            print("  ERROR:", x)
        if len(err) > 10:
            print("  ... %d errors total" % len(err))
    return ok, rep


def main():
    dc = load("dcert14.json")
    G = [[F(x) for x in r] for r in dc["gram"]]
    va = json.load(open(SCR + "enum_a.json"))["vectors"]
    vb = json.load(open(SCR + "enum_b.json"))["vectors"]
    assert set(map(tuple, va)) == set(map(tuple, vb))
    ok, rep = check(dc, va, G)
    print("[5] all certificates valid and complete:", ok)
    mn = rep["min_ratio"]
    print("[5] min over entries of (2t)^2/(w.w) =", mn, "=", float(mn), " (Lw = 77/5 = 15.4; >= Lw:", mn >= F(77, 5), ")")
    print("    attained at %d entries; first few:" % len(rep["argmin"]))
    for v in rep["argmin"][:6]:
        print("     ", v, " v.v =", bil(G, v, v))
    # per class
    cls = {}
    for r, i in rep["ratios"]:
        v = dc["certs"][i]["v"]
        nv = bil(G, v, v)
        c = "horizontal" if v[12] == 0 and v[13] == 0 else "layer"
        key = (c, nv if c == "horizontal" else "any")
        if key not in cls or r < cls[key][0]:
            cls[key] = (r, v)
    for k, (r, v) in sorted(cls.items(), key=lambda kv: str(kv[0])):
        print("    class", k, ": min ratio", r, "=", float(r), " at v =", v)
    # distribution of number of h per entry
    print("    #h per entry:", sorted(Counter(len(e["mu"]) for e in dc["certs"]).items()))
    json.dump({"argmin": rep["argmin"], "class_min": {str(k): [str(r), v] for k, (r, v) in cls.items()},
               "ratios": [[str(r), i] for r, i in rep["ratios"]]}, open(SCR + "dcert_ratios.json", "w"))
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
