#!/usr/bin/env python3
"""Independent exact verifier for the claim chi(R^11) <= 115248 (run geo2).

Written only from chrom/d11/SPEC11.md, chrom/FORMATS.md (part 2) and chrom/SPEC.md (colouring lemma).

usage: python3 verify_claim11.py claim_115248.json [--root DIR]

Paths inside the claim are relative to the prestige-geo/ directory (auto-detected: the nearest ancestor of the claim
file in which the claim's "lattice" path exists; override with --root).

Every decision is made in exact rational arithmetic (gmpy2.mpq; integers are Python ints).  No floating point is used
in any check; floats appear only in printed diagnostics.  The covering-radius certificate of the 10-dim base lattice
(vertex list, membership, completeness) is NOT re-verified here: it is delegated to a separate run (see S2).

Checks
 S0 claim file fields (n = 11, colours)
 S1 lattice file: G11 symmetric, positive definite (exact LDL pivots), leading 10x10 block == base Gram,
    t2 = Schur complement > 0 (two independent exact computations), sub integer 11x11 with |det| = colours
 S2 base covrad: gram == base Gram, n = 10, R2_upper read (vertex-list verification delegated)
 S3 U11 = 4 R2_upper + t2 <= U, Lw > U, cutoff >= (sqrt Lw + sqrt U)^2 (exact)
 S4 dcert n / gram / sub / index agree with the lattice file and the claim
 S5 every certificate valid (FORMATS.md part 2) and its v a nonzero vector of G11
 S6 completeness: exact Fincke-Pohst enumeration of all nonzero v in G11 with v.v < cutoff; each needs a
    certificate for v or -v
"""
import sys, os, json, math, argparse
from gmpy2 import mpq, mpz

N = 11
RESULTS = []


def report(tag, ok, msg=""):
    RESULTS.append((tag, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {msg}", flush=True)


class Bad(Exception):
    pass


# ---------------------------------------------------------------- parsing (strict, exact)
def Q(x):
    """Parse a rational given as int or string 'p' / 'p/q'. Floats / bools are rejected."""
    if isinstance(x, bool) or isinstance(x, float):
        raise Bad(f"non-exact number {x!r}")
    if isinstance(x, int):
        return mpq(x)
    if isinstance(x, str):
        s = x.strip()
        if not s or any(ch not in "0123456789-+/" for ch in s) or s.count("/") > 1:
            raise Bad(f"bad rational string {x!r}")
        p, _, q = s.partition("/")
        if q and int(q) == 0:
            raise Bad(f"zero denominator {x!r}")
        return mpq(int(p), int(q)) if q else mpq(int(p))
    raise Bad(f"bad rational {x!r}")


def I(x):
    """Parse an integer (int, or string holding an integer)."""
    if isinstance(x, bool) or isinstance(x, float):
        raise Bad(f"non-integer {x!r}")
    if isinstance(x, int):
        return x
    if isinstance(x, str):
        s = x.strip()
        if "/" in s:
            q = Q(s)
            if q.denominator != 1:
                raise Bad(f"non-integer {x!r}")
            return int(q.numerator)
        return int(s)
    raise Bad(f"non-integer {x!r}")


def qmat(M, n, name):
    if not isinstance(M, list) or len(M) != n or any(not isinstance(r, list) or len(r) != n for r in M):
        raise Bad(f"{name} is not {n}x{n}")
    return [[Q(e) for e in r] for r in M]


def imat(M, rows, cols, name):
    if not isinstance(M, list) or len(M) != rows or any(not isinstance(r, list) or len(r) != cols for r in M):
        raise Bad(f"{name} is not {rows}x{cols}")
    return [[I(e) for e in r] for r in M]


def ivec(v, n, name):
    if not isinstance(v, list) or len(v) != n:
        raise Bad(f"{name} is not an integer {n}-vector")
    return [I(e) for e in v]


# ---------------------------------------------------------------- exact linear algebra
def ldl_pivots(A):
    """Pivots of Gaussian elimination without pivoting (exact). A symmetric matrix is positive definite iff all pivots
    are > 0 (pivot_k = det(A_k)/det(A_{k-1}), leading principal minors). Returns list (stops at a non-positive pivot)."""
    n = len(A)
    M = [row[:] for row in A]
    piv = []
    for k in range(n):
        p = M[k][k]
        piv.append(p)
        if p <= 0:
            return piv
        for i in range(k + 1, n):
            f = M[i][k] / p
            if f:
                for j in range(k, n):
                    M[i][j] -= f * M[k][j]
    return piv


def det_int(M):
    """Exact integer determinant (Bareiss)."""
    n = len(M)
    A = [[mpz(x) for x in r] for r in M]
    sign, prev = 1, mpz(1)
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return int(sign * A[n - 1][n - 1])


def solve(A, b):
    """Exact solve A x = b (A square nonsingular rational), Gauss-Jordan with row pivoting."""
    n = len(A)
    M = [[mpq(x) for x in A[i]] + [mpq(b[i])] for i in range(n)]
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None:
            raise Bad("singular matrix")
        M[k], M[p] = M[p], M[k]
        pk = M[k][k]
        M[k] = [x / pk for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]
                M[i] = [a - f * c for a, c in zip(M[i], M[k])]
    return [M[i][n] for i in range(n)]


def inverse(A):
    n = len(A)
    cols = [solve(A, [1 if i == j else 0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def matvec(G, v):
    return [sum((g * x for g, x in zip(row, v) if x), mpq(0)) for row in G]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), mpq(0))


def qform(G, v):
    return dot(v, matvec(G, v))


def fstr(q):
    return f"{q} (~{float(q):.10g})"


# ---------------------------------------------------------------- exact Fincke-Pohst
def lll_transform(B):
    """Unimodular integer T with T B T^T (hopefully) LLL-reduced. Used only to speed up enumeration; correctness of the
    enumeration only needs T integer with det = +-1, which the caller checks exactly. Falls back to identity."""
    n = len(B)
    try:
        import flint
        den = 1
        for r in B:
            for x in r:
                den = den * int(x.denominator) // math.gcd(den, int(x.denominator))
        Bi = flint.fmpz_mat([[int(x * den) for x in r] for r in B])
        _, T = Bi.lll(transform=True, rep="gram", gram="exact")
        return [[int(T[i, j]) for j in range(n)] for i in range(n)], "python-flint LLL"
    except Exception as e:  # pragma: no cover
        return [[1 if i == j else 0 for j in range(n)] for i in range(n)], f"identity (LLL unavailable: {e})"


def enumerate_short(B, bound):
    """All integer x != 0 with x^T B x < bound (B rational positive definite), fully exact (no floats).
    Uses B = R^T D R (R unit upper triangular):  x^T B x = sum_i D_i (x_i - c_i)^2, c_i = -sum_{j>i} R_ij x_j.
    At level i with remaining budget r the feasible x_i form the integer points of an interval centred at c_i; if
    nonempty it contains floor(c_i) or floor(c_i)+1, so we scan down from floor(c_i) and up from floor(c_i)+1 while the
    exact condition D_i (x_i - c_i)^2 < r holds."""
    n = len(B)
    D = [mpq(0)] * n
    R = [[mpq(0)] * n for _ in range(n)]
    for i in range(n):
        D[i] = B[i][i] - sum((D[k] * R[k][i] ** 2 for k in range(i)), mpq(0))
        if D[i] <= 0:
            raise Bad("enumeration Gram not positive definite")
        R[i][i] = mpq(1)
        for j in range(i + 1, n):
            R[i][j] = (B[i][j] - sum((D[k] * R[k][i] * R[k][j] for k in range(i)), mpq(0))) / D[i]
    out = []
    x = [0] * n
    nodes = [0]

    def rec(i, r):
        nodes[0] += 1
        c = -sum((R[i][j] * x[j] for j in range(i + 1, n) if x[j]), mpq(0))
        f = int(c.numerator // c.denominator)  # floor(c), exact
        for start, step in ((f, -1), (f + 1, 1)):
            xi = start
            while True:
                t = D[i] * (xi - c) ** 2
                if not t < r:
                    break
                x[i] = xi
                if i == 0:
                    if any(x):
                        out.append(list(x))
                else:
                    rec(i - 1, r - t)
                xi += step
        x[i] = 0

    rec(n - 1, mpq(bound))
    return out, nodes[0]


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("claim")
    ap.add_argument("--root", default=None, help="directory the claim's paths are relative to (default: auto)")
    ap.add_argument("--n", type=int, default=11, help="dimension (11 for the real claim; toy tests use 3)")
    args = ap.parse_args()
    global N
    N = args.n
    n, nb = N, N - 1

    claim_path = os.path.abspath(args.claim)
    claim = json.load(open(claim_path))
    root = args.root
    if root is None:
        d = os.path.dirname(claim_path)
        while True:
            if os.path.exists(os.path.join(d, str(claim.get("lattice", "")))):
                root = d
                break
            if os.path.dirname(d) == d:
                root = os.path.dirname(claim_path)
                break
            d = os.path.dirname(d)
    print(f"claim: {claim_path}\nroot : {root}")

    def P(key):
        return os.path.join(root, claim[key])

    # ---- S0 claim
    try:
        colours = I(claim["colours"])
        ok = I(claim["n"]) == n and colours > 0
        for k in ("lattice", "base_lattice", "base_covrad", "dcert"):
            ok = ok and os.path.exists(P(k))
        report("S0 claim fields", ok, f"n={claim.get('n')} colours={colours} files exist={ok}")
    except Exception as e:
        report("S0 claim fields", False, repr(e))
        return finish()

    # ---- S1 lattice file
    t2 = None
    try:
        lat = json.load(open(P("lattice")))
        base = json.load(open(P("base_lattice")))
        G = qmat(lat["gram"], n, "G11")
        G10 = qmat(base["gram"], nb, "base gram")
        sub = imat(lat["sub"], n, n, "G11 sub")
        sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
        report("S1a G11 symmetric", sym)
        piv = ldl_pivots(G)
        pd = len(piv) == n and all(p > 0 for p in piv)
        report("S1b G11 positive definite (exact LDL pivots)", pd,
               f"min pivot {fstr(min(piv))}" if piv else "")
        sym10 = all(G10[i][j] == G10[j][i] for i in range(nb) for j in range(nb))
        lead = all(G[i][j] == G10[i][j] for i in range(nb) for j in range(nb))
        report("S1c leading block of G11 == base Gram", lead and sym10, f"base symmetric={sym10}")
        # t2 two ways: (1) q - g^T G10^{-1} g via exact solve, (2) last LDL pivot = det G11 / det G10
        g = [G[i][nb] for i in range(nb)]
        c = solve(G10, g)
        t2 = G[nb][nb] - dot(g, c)
        t2b = piv[-1] if len(piv) == n else None
        report("S1d t2 = Schur complement > 0", t2 > 0 and t2 == t2b,
               f"t2 = {fstr(t2)}; equals last LDL pivot: {t2 == t2b}; c = G10^-1 g = [{', '.join(str(x) for x in c)}]")
        dsub = det_int(sub)
        report("S1e sub integer, |det sub| == colours", abs(dsub) == colours, f"det sub = {dsub}, colours = {colours}")
        # informational: structure described in SPEC11 (not required by the lemma)
        try:
            bsub = imat(base["sub"], nb, nb, "base sub")
            m_row = sub[nb]
            shape = all(sub[i][:nb] == bsub[i] and sub[i][nb] == 0 for i in range(nb)) and all(x == 0 for x in m_row[:nb])
            print(f"   info: sub = (base sub padded with 0) + (0,...,0,{m_row[nb]}): {shape}")
        except Exception as e:
            print(f"   info: base sub comparison skipped ({e!r})")
    except Exception as e:
        report("S1 lattice file", False, repr(e))
        return finish()
    if not (sym and pd):
        return finish()

    # ---- S2 base covrad
    R2u = None
    try:
        cov = json.load(open(P("base_covrad")))
        cg = qmat(cov["gram"], nb, "covrad gram")
        same = all(cg[i][j] == G10[i][j] for i in range(nb) for j in range(nb))
        nn = I(cov["n"]) == nb
        R2u = Q(cov["R2_upper"])
        report("S2 base covrad gram == base Gram, n == %d" % nb, same and nn and R2u > 0,
               f"R2_upper = {fstr(R2u)}")
        print(f"   DELEGATED: validity/completeness of the {nb}-dim covrad certificate (vertices_file="
              f"{cov.get('vertices_file')!r}) is NOT checked here; it is checked separately by "
              f"chrom/verify2/verify_direct.py + chrom/verify2/complete_check2.py. R2_upper used: {R2u}")
    except Exception as e:
        report("S2 base covrad", False, repr(e))
        return finish()

    # ---- S3 / S4 dcert header
    try:
        dc = json.load(open(P("dcert")))
        U, Lw, cutoff = Q(dc["U"]), Q(dc["Lw"]), Q(dc["cutoff"])
        U11 = 4 * R2u + t2
        report("S3a U11 = 4 R2_upper + t2 <= U", U11 <= U, f"U11 = {fstr(U11)}, U = {fstr(U)}, U - U11 = {fstr(U - U11)}")
        report("S3b Lw > U", Lw > U and U > 0, f"Lw = {fstr(Lw)}, Lw - U = {fstr(Lw - U)}, Lw/U = {float(Lw / U):.10g}")
        e1 = cutoff - Lw - U
        okc = Lw > 0 and U > 0 and e1 >= 0 and e1 * e1 >= 4 * Lw * U
        report("S3c cutoff >= (sqrt Lw + sqrt U)^2", okc,
               f"cutoff = {fstr(cutoff)}, (sqrt Lw+sqrt U)^2 ~ {(math.sqrt(Lw) + math.sqrt(U)) ** 2:.10g}")
        dG = qmat(dc["gram"], n, "dcert gram")
        dS = imat(dc["sub"], n, n, "dcert sub")
        okg = all(dG[i][j] == G[i][j] for i in range(n) for j in range(n))
        oks = dS == sub
        okn = I(dc["n"]) == n
        oki = I(dc["index"]) == colours if "index" in dc else True
        report("S4 dcert n/gram/sub/index == lattice file / claim", okg and oks and okn and oki,
               f"gram={okg} sub={oks} n={okn} index={oki}")
    except Exception as e:
        report("S3/S4 dcert header", False, repr(e))
        return finish()

    # ---- S5 certificates
    subinv = inverse([[mpq(x) for x in r] for r in sub])
    subinvT = [[subinv[i][j] for i in range(n)] for j in range(n)]
    certs = dc.get("certs")
    covered = {}
    nbad = 0
    minD2 = None
    first_bad = []
    hnorm_cache = {}
    if not isinstance(certs, list):
        report("S5 certificates", False, "certs missing")
        return finish()
    for k, ce in enumerate(certs):
        why = None
        try:
            v = ivec(ce["v"], n, "v")
            if not any(v):
                raise Bad("v = 0")
            a = matvec(subinvT, v)  # a = v sub^{-1}  (a_j = sum_i v_i Sinv_ij)
            if any(x.denominator != 1 for x in a):
                raise Bad("v not in G11 (non-integer coordinates w.r.t. sub)")
            if [sum(int(a[i]) * sub[i][j] for i in range(n)) for j in range(n)] != v:
                raise Bad("v != a sub")
            Gv = matvec(G, v)
            w = [mpq(0)] * n
            beta = mpq(0)
            mus = ce["mu"]
            if not isinstance(mus, list) or not mus:
                raise Bad("empty mu")
            for item in mus:
                if not isinstance(item, list) or len(item) != 2:
                    raise Bad("bad mu entry")
                h = ivec(item[0], n, "h")
                mu = Q(item[1])
                if mu < 0:
                    raise Bad(f"negative mu {mu}")
                if mu == 0:
                    continue
                th = tuple(h)
                hh = hnorm_cache.get(th)
                if hh is None:
                    hh = qform(G, h)
                    hnorm_cache[th] = hh
                for i in range(n):
                    if h[i]:
                        w[i] += mu * h[i]
                beta += mu * hh / 2
            ww = qform(G, w)
            s = dot(w, Gv) / 2 - beta
            if not s > 0:
                raise Bad(f"s = {s} <= 0")
            if not ww > 0:
                raise Bad("w.w <= 0")
            if not 4 * s * s >= Lw * ww:
                raise Bad(f"(2s)^2/(w.w) = {float(4 * s * s / ww):.10g} < Lw")
            d2 = 4 * s * s / ww
            if minD2 is None or d2 < minD2:
                minD2 = d2
            key = max(tuple(v), tuple(-x for x in v))
            covered[key] = covered.get(key, 0) + 1
        except Exception as e:
            why = repr(e)
        if why:
            nbad += 1
            if len(first_bad) < 5:
                first_bad.append((k, why))
    report("S5 every certificate valid and v in G11", nbad == 0 and len(certs) > 0,
           f"{len(certs)} certificates, {nbad} invalid, {len(covered)} distinct +-v" +
           ("".join(f"\n     cert #{k}: {w}" for k, w in first_bad)))
    if minD2 is not None:
        print(f"   min certified D^2 lower bound (2s)^2/(w.w) over valid certs: {float(minD2):.12g}  (Lw = {float(Lw):.12g})")

    # ---- S6 completeness
    Gs = [[sum((sub[i][k] * G[k][l] * sub[j][l] for k in range(n) for l in range(n) if sub[i][k] and sub[j][l]), mpq(0))
           for j in range(n)] for i in range(n)]
    T, how = lll_transform(Gs)
    dT = det_int(T)
    if abs(dT) != 1:
        T, how = [[1 if i == j else 0 for j in range(n)] for i in range(n)], f"identity (LLL transform det {dT})"
    Gr = [[sum((T[i][k] * Gs[k][l] * T[j][l] for k in range(n) for l in range(n) if T[i][k] and T[j][l]), mpq(0))
           for j in range(n)] for i in range(n)]
    xs, nodes = enumerate_short(Gr, cutoff)
    TS = [[sum(T[i][k] * sub[k][j] for k in range(n)) for j in range(n)] for i in range(n)]  # rows: reduced basis of G11
    found = set()
    normfail = 0
    for x in xs:
        v = [sum(x[i] * TS[i][j] for i in range(n)) for j in range(n)]
        if not qform(G, v) < cutoff or not any(v):
            normfail += 1
        found.add(max(tuple(v), tuple(-y for y in v)))
    missing = sorted(found - set(covered))
    extra = set(covered) - found
    dup = sum(1 for k in covered if covered[k] > 1)
    report("S6 completeness: every nonzero v in G11 with v.v < cutoff has a certificate (up to sign)",
           not missing and normfail == 0 and len(xs) == 2 * len(found),
           f"reduction: {how}; {nodes} search nodes; {len(xs)} vectors = {len(found)} +-pairs; "
           f"missing {len(missing)}; certs for vectors outside the list {len(extra)} (harmless); duplicate certs {dup}" +
           ("".join(f"\n     missing v = {list(m)} (v.v = {float(qform(G, list(m))):.8g})" for m in missing[:5])))
    if found:
        mn = min(qform(G, list(k)) for k in found)
        print(f"   shortest nonzero vector of G11 found: v.v = {fstr(mn)}")
    print(f"   margins: Lw - U = {float(Lw - U):.6g}, Lw/U = {float(Lw / U):.10g}, U - U11 = {float(U - U11):.6g}")
    return finish()


def finish():
    allok = bool(RESULTS) and all(ok for _, ok in RESULTS)
    need = {"S0", "S1a", "S1b", "S1c", "S1d", "S1e", "S2", "S3a", "S3b", "S3c", "S4", "S5", "S6"}
    have = {t.split()[0] for t, _ in RESULTS}
    allok = allok and need <= have
    print("=" * 70)
    print("OVERALL: " + (f"PASS (given the delegated {N - 1}-dim covering-radius certificate check)" if allok else "FAIL"))
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
