#!/usr/bin/env python3
"""Generate calibration lattices (exact rational Gram matrices) as JSON files.
usage: python3 gen_lattices.py OUTDIR
"""
import sys, os, json, itertools
from fractions import Fraction as Fr

E8_CARTAN = [
    [2, -1, 0, 0, 0, 0, 0, 0],
    [-1, 2, -1, 0, 0, 0, 0, 0],
    [0, -1, 2, -1, 0, 0, 0, 0],
    [0, 0, -1, 2, -1, 0, 0, 0],
    [0, 0, 0, -1, 2, -1, 0, -1],
    [0, 0, 0, 0, -1, 2, -1, 0],
    [0, 0, 0, 0, 0, -1, 2, 0],
    [0, 0, 0, 0, -1, 0, 0, 2],
]


def an_cartan(n):
    return [[2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(n)] for i in range(n)]


def inverse(M):
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def dn_gram(n):
    # basis e1-e2, e2-e3, ..., e_{n-1}-e_n, e_{n-1}+e_n
    B = []
    for i in range(n - 1):
        v = [0] * n; v[i] = 1; v[i + 1] = -1; B.append(v)
    v = [0] * n; v[n - 2] = 1; v[n - 1] = 1; B.append(v)
    return [[sum(a * b for a, b in zip(u, w)) for w in B] for u in B]


def lamination(G8, cg, t2):
    """9-dim lattice {(lam + j g, j t)}: G8 = Gram of the 8-dim lattice, g = sum cg_i b_i (rational), t2 = t^2."""
    n = len(G8)
    Gg = [sum(Fr(G8[i][k]) * cg[k] for k in range(n)) for i in range(n)]
    gg = sum(cg[i] * Gg[i] for i in range(n))
    G = [[Fr(G8[i][j]) for j in range(n)] + [Gg[i]] for i in range(n)]
    G.append(Gg + [gg + t2])
    return G


def save(outdir, name, G, note=""):
    n = len(G)
    d = {"n": n, "name": name, "note": note, "gram": [[str(Fr(x)) for x in row] for row in G]}
    with open(os.path.join(outdir, name + ".json"), "w") as f:
        json.dump(d, f)
    print("wrote", name, "n =", n)


def find_norm8_e8():
    # a vector w of norm 8 in E8 (Cartan coordinates) that is not twice a root
    C = E8_CARTAN
    for x in itertools.product(range(-2, 3), repeat=8):
        nn = sum(x[i] * C[i][j] * x[j] for i in range(8) for j in range(8))
        if nn == 8 and any(v % 2 for v in x):
            return list(x)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "lattices"
    os.makedirs(out, exist_ok=True)
    save(out, "E8", E8_CARTAN, "E8 min norm 2; expect R^2=1, 240 facets, 19440 vertices")
    for n in (4, 8, 9):
        save(out, "A%dstar" % n, inverse(an_cartan(n)),
             "A_n^* dual of A_n(min norm 2); expect R^2=n(n+2)/(12(n+1)) = %s" % Fr(n * (n + 2), 12 * (n + 1)))
    save(out, "Z9", [[int(i == j) for j in range(9)] for i in range(9)], "expect R^2=9/4, 18 facets, 512 vertices")
    save(out, "D9", dn_gram(9), "expect R^2=9/4")
    w = find_norm8_e8()
    print("norm-8 vector w =", w)
    G8 = [[Fr(3, 2) * x for x in row] for row in E8_CARTAN]
    cg = [Fr(x, 3) for x in w]
    save(out, "LamE8_t115", lamination(G8, cg, Fr(23, 20) ** 2),
         "E8(min norm 3) laminated at height t=23/20 with offset g=w/3, w=%s (norm 8 in min-norm-2 scale, shallow hole)" % w)
    # smaller mid-size test: 8-dim lamination of E7?  use A8* x nothing; instead a 9-dim lamination with t=1
    save(out, "LamE8_t095", lamination(G8, cg, Fr(19, 20) ** 2),
         "E8(min norm 3) laminated at height t=19/20 with offset g=w/3")
