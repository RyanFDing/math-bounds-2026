"""Items 1, 2, 3: exact sanity of G, files, K12 block, |det sub|, cutoff inequality, layer structure."""
import sys
from collections import Counter
from fractions import Fraction as F

from common import load, mat, qf


def det_frac(A):
    """Exact determinant by Gaussian elimination over Q."""
    A = [list(r) for r in A]
    n = len(A)
    det = F(1)
    for c in range(n):
        p = None
        for r in range(c, n):
            if A[r][c] != 0:
                p = r
                break
        if p is None:
            return F(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            det = -det
        det *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [A[r][j] - f * A[c][j] for j in range(n)]
    return det


def inverse(A):
    n = len(A)
    M = [list(A[i]) + [F(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(2 * n)]
    return [r[n:] for r in M]


def ldl_pivots(G):
    n = len(G)
    L = [[F(0)] * n for _ in range(n)]
    d = [F(0)] * n
    for i in range(n):
        for j in range(i):
            s = G[i][j]
            for k in range(j):
                s -= L[i][k] * L[j][k] * d[k]
            L[i][j] = s / d[j]
        s = G[i][i]
        for k in range(i):
            s -= L[i][k] ** 2 * d[k]
        d[i] = s
    return d


def main():
    ok = True
    lat = load("lattice14.json")
    dc = load("dcert14.json")
    cl = load("claim14.json")
    G = mat(lat["gram"])
    n = len(G)
    print("n =", n, lat["n"], dc["n"], cl["n"])
    assert n == 14 == lat["n"] == dc["n"] == cl["n"]
    # --- item 1 ---
    sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
    d = ldl_pivots(G)
    pd = all(x > 0 for x in d)
    print("[1] symmetric:", sym, " LDL pivots all > 0:", pd)
    print("    pivots:", [str(x) for x in d])
    detG = F(1)
    for x in d:
        detG *= x
    print("    det G =", detG, "=", float(detG))
    ok &= sym and pd
    same_gram = mat(dc["gram"]) == G
    same_sub = dc["sub"] == lat["sub"]
    print("[1] dcert gram == lattice gram:", same_gram, "; dcert sub == lattice sub:", same_sub)
    ok &= same_gram and same_sub
    fields = {
        "colours": (cl["colours"], dc["index"], lat["colours"]),
        "tau2": (F(cl["tau2"]), F(lat["tau2"])),
        "U_used vs dcert U": (F(cl["U_used"]), F(dc["U"])),
        "Lw": (F(cl["Lw"]), F(dc["Lw"])),
        "cutoff": (F(cl["cutoff"]), F(dc["cutoff"])),
    }
    for k, v in fields.items():
        e = all(x == v[0] for x in v)
        print("[1] field", k, [str(x) for x in v], "match:", e)
        ok &= e
    G12 = [r[:12] for r in G[:12]]
    integral = all(x.denominator == 1 for r in G12 for x in r)
    det12 = det_frac(G12)
    print("[1] G12 integral:", integral, " det G12 =", det12)
    ok &= integral and det12 == 729
    # min norm / count of norm-4 vectors (exact Fincke-Pohst from enum_a, all vectors <= 6)
    from enum_a import fp_enum
    xs, nodes = fp_enum(G12, F(6))
    cnt = Counter(qf(G12, x) for x in xs if any(x))
    print("[1] K12 vectors by norm (<=6):", sorted(cnt.items()))
    ok &= min(cnt) == 4 and cnt[F(4)] == 756
    # --- item 2 ---
    S = lat["sub"]
    sint = all(isinstance(x, int) for r in S for x in r)
    dS = det_frac([[F(x) for x in r] for r in S])
    print("[2] sub rows integer:", sint, " det sub =", dS, " |det| == 3720087 == 7*3^12:", abs(dS) == 3720087 == 7 * 3 ** 12)
    ok &= sint and abs(dS) == 3720087
    # structure: rows 0..11 = 3 e_i; rows 12,13 = (0,..,0,3,1), (0,..,0,-1,2)
    struct = all(S[i] == [3 * int(i == j) for j in range(14)] for i in range(12)) and \
        S[12] == [0] * 12 + [3, 1] and S[13] == [0] * 12 + [-1, 2]
    print("[2] sub = 3*Z^12 (first 12 coords) + layer rows (3,1),(-1,2) [det 7]:", struct)
    # layer: Schur complement and offsets
    G12i = inverse(G12)
    Gc = [[G[i][j] for j in (12, 13)] for i in range(12)]
    c13 = [sum(G12i[i][k] * Gc[k][0] for k in range(12)) for i in range(12)]
    c14 = [sum(G12i[i][k] * Gc[k][1] for k in range(12)) for i in range(12)]
    Sch = [[G[12 + a][12 + b] - sum(Gc[k][a] * (c13, c14)[b][k] for k in range(12)) for b in range(2)] for a in range(2)]
    tau2 = F(lat["tau2"])
    print("[2] Schur complement:", [[str(x) for x in r] for r in Sch], " == tau2*[[1,-1/2],[-1/2,1]]:",
          Sch == [[tau2, -tau2 / 2], [-tau2 / 2, tau2]])
    print("    c13 == file:", c13 == [F(x) for x in lat["c13"]], " c14 == file:", c14 == [F(x) for x in lat["c14"]])
    # 3*c13, 3*c14 modulo K12*? report denominators
    from math import lcm
    print("    lcm denominators c13,c14:", lcm(*[x.denominator for x in c13 + c14]))
    # min layer norm of Gamma14's projection: tau2 * min Q(a,b) over (a,b) in <(3,1),(-1,2)>
    qmin = min((a * a - a * b + b * b, a, b) for a in range(-6, 7) for b in range(-6, 7)
               if (a, b) != (0, 0) and (a - 3 * b) % 7 == 0)
    print("    layer sublattice {(a,b): a = 3b mod 7}: min Q(a,b)=a^2-ab+b^2 =", qmin[0], "at", qmin[1:],
          " -> projected norm", tau2 * qmin[0])
    # --- item 3 ---
    Lw, U, cut = F(cl["Lw"]), F(cl["U_used"]), F(cl["cutoff"])
    A = cut - Lw - U
    c3 = A >= 0 and A * A >= 4 * Lw * U
    print("[3] cutoff - Lw - U =", A, "; (.)^2 =", A * A, "; 4 Lw U =", 4 * Lw * U, "; cutoff >= (sqrtLw+sqrtU)^2:", c3)
    print("    Lw > U:", Lw > U)
    ok &= c3 and Lw > U
    print("ALL ITEMS 1-3 OK:", ok)
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
