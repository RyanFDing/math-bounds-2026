"""Method (b): structured enumeration of Gamma14 vectors with v.v < 61, independent of enum_a (no LLL, no shared
enumerator; only the JSON loader is shared).

Gamma14 = { (3k, a, b) : k in Z^12, (a,b) in Z^2 with a = 3b (mod 7) }  (rows of `sub`; checked below by solving).
For x = sum_{i<12} y_i b_i + a b13 + b b14:  x.x = (y + a c13 + b c14)^T G12 (y + a c13 + b c14) + tau2 (a^2 - ab + b^2),
with c_l = G12^{-1} G[0..11][l] (computed here) and the Schur complement checked = tau2 [[1,-1/2],[-1/2,1]].
With y = 3k:  x.x = 9 |k + o|^2_{G12} + tau2 Q(a,b),  o = (a c13 + b c14)/3.
K12 close-vector enumeration: decomposition G12 = M^T E M (M unit LOWER triangular), coordinates fixed in the order
k_0, k_1, ..., k_11 (opposite order to enum_a).  Every candidate is re-checked with the full 14x14 G.
"""
import json
import time
from fractions import Fraction as F
from math import floor, isqrt

from common import load

SCR = "/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/"


def solve(A, bvec):
    """Solve A x = b over Q (Gauss-Jordan, partial pivot on first nonzero)."""
    n = len(A)
    M = [[F(v) for v in A[i]] + [F(bvec[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        inv = 1 / M[c][c]
        M[c] = [v * inv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def udu(A):
    """A = M^T diag(E) M, M unit lower triangular."""
    n = len(A)
    M = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    E = [F(0)] * n
    for i in range(n - 1, -1, -1):
        E[i] = A[i][i] - sum((M[k][i] ** 2 * E[k] for k in range(i + 1, n)), F(0))
        assert E[i] > 0
        for j in range(i):
            M[i][j] = (A[i][j] - sum((M[k][i] * M[k][j] * E[k] for k in range(i + 1, n)), F(0))) / E[i]
    return M, E


def int_interval(s, r):
    """All integers k with (k + s)^2 <= r (r >= 0 Fraction), exact."""
    if r < 0:
        return range(0)
    # approximate sqrt(r) from below via isqrt on a scaled integer, then fix up exactly
    sc = 10 ** 6
    approx = F(isqrt((r.numerator * sc * sc) // r.denominator), sc)  # <= sqrt(r)
    lo = floor(-s - approx) - 1
    hi = floor(-s + approx) + 1

    def ok(k):
        return (k + s) ** 2 <= r

    while ok(lo):
        lo -= 1
    while not ok(lo + 1) and lo + 1 <= hi:
        lo += 1
    while ok(hi):
        hi += 1
    while not ok(hi - 1) and hi - 1 >= lo:
        hi -= 1
    return range(lo + 1, hi)


def cvp_all(M, E, o, B):
    """All k in Z^n with (k+o)^T A (k+o) <= B, where A = M^T E M."""
    n = len(E)
    out = []
    k = [0] * n
    y = [F(0)] * n

    def rec(i, rem):
        s = o[i] + sum((M[i][j] * y[j] for j in range(i)), F(0))
        for ki in int_interval(s, rem / E[i]):
            k[i] = ki
            y[i] = ki + o[i]
            nrem = rem - E[i] * (ki + s) ** 2
            if i == n - 1:
                out.append(list(k))
            else:
                rec(i + 1, nrem)

    rec(0, F(B))
    return out


def norm14(G, v):
    n = len(v)
    return sum((G[i][j] * v[i] * v[j] for i in range(n) for j in range(n) if v[i] and v[j]), F(0))


def main():
    t0 = time.time()
    lat = load("lattice14.json")
    G = [[F(x) for x in r] for r in lat["gram"]]
    S = lat["sub"]
    n = 14
    cutoff = F(61)
    # membership description of Gamma14: v in Gamma14 <=> solve(S^T x = v) integral.  Check the claimed description
    ST = [[S[j][i] for j in range(n)] for i in range(n)]
    for test in ([3] + [0] * 13, [0] * 12 + [3, 1], [0] * 12 + [-1, 2], [0] * 12 + [1, 0], [0] * 12 + [3, 0],
                 [1] + [0] * 13, [0] * 12 + [7, 0], [0] * 12 + [0, 7], [0] * 12 + [-2, 3]):
        x = solve(ST, test)
        integ = all(t.denominator == 1 for t in x)
        desc = all(test[i] % 3 == 0 for i in range(12)) and (test[12] - 3 * test[13]) % 7 == 0
        assert integ == desc, (test, x)
    G12 = [r[:12] for r in G[:12]]
    c13 = solve(G12, [G[i][12] for i in range(12)])
    c14 = solve(G12, [G[i][13] for i in range(12)])
    tau2 = G[12][12] - sum(G[i][12] * c13[i] for i in range(12))
    s12 = G[12][13] - sum(G[i][12] * c14[i] for i in range(12))
    s22 = G[13][13] - sum(G[i][13] * c14[i] for i in range(12))
    assert s22 == tau2 and s12 == -tau2 / 2, (tau2, s12, s22)
    print("tau2 =", tau2)
    M, E = udu(G12)
    # layer pairs
    R = 6
    pairs = []
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a - 3 * b) % 7:
                continue
            q = a * a - a * b + b * b
            if tau2 * q < cutoff:
                pairs.append((a, b, q))
    # completeness of the (a,b) box: Q(a,b) >= (3/4) max(a^2, b^2) and (3/4)*49*tau2 > 61
    assert F(3, 4) * (R + 1) ** 2 * tau2 >= cutoff
    print("layer pairs (a,b) with tau2*Q < 61:", len(pairs), sorted(set(p[2] for p in pairs)))
    res = {}
    for a, b, q in pairs:
        o = [(a * c13[i] + b * c14[i]) / 3 for i in range(12)]
        B = (cutoff - tau2 * q) / 9
        ks = cvp_all(M, E, o, B)
        cnt = 0
        for k in ks:
            v = [3 * x for x in k] + [a, b]
            if not any(v):
                continue
            nv = norm14(G, v)
            # cross-check the structural norm identity
            yo = [k[i] + o[i] for i in range(12)]
            ident = 9 * sum((G12[i][j] * yo[i] * yo[j] for i in range(12) for j in range(12)), F(0)) + tau2 * q
            assert ident == nv
            if nv < cutoff:
                res[tuple(v)] = nv
                cnt += 1
        if cnt:
            print("  (a,b)=(%d,%d) Q=%d: %d vectors" % (a, b, q, cnt))
    print("total nonzero v in Gamma14 with v.v < 61:", len(res), " time", round(time.time() - t0, 1))
    from collections import Counter
    c = Counter(res.values())
    print("horizontal (a=b=0):", sum(1 for v in res if v[12] == 0 and v[13] == 0),
          " norms 36:", c[F(36)], " 54:", c[F(54)])
    # compare with method (a)
    A = json.load(open(SCR + "enum_a.json"))
    sa = set(tuple(v) for v in A["vectors"])
    sb = set(res)
    print("method (a) count:", len(sa), " method (b) count:", len(sb), " sets equal:", sa == sb)
    print("in a not b:", len(sa - sb), " in b not a:", len(sb - sa))
    json.dump({"vectors": [list(v) for v in sorted(sb)]}, open(SCR + "enum_b.json", "w"))
    return sa == sb


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
