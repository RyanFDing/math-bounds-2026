#!/usr/bin/env python3
"""Cross-check of dist(c_l, K12*)^2 with a different enumeration tree: random unimodular change of basis
m = U m' (so Q' = U^T Q U, t' = U^{-1} t), larger radius 1, and a sanity test: the minimal vectors of K12*
(t = 0) must number 756 with norm 4/3. Exact (Fractions)."""
import json, random, sys
from fractions import Fraction as F
sys.path.insert(0, "/home/user/idea-loop/review4/lemma")
from exact_inputs import mat_inv, matvec, fincke_pohst, qf

ROOT = "/home/user/idea-loop/r12/records/chi14"
lat = json.load(open(f"{ROOT}/lattice14.json"))
G = [[F(x) for x in row] for row in lat["gram"]]
G12 = [row[:12] for row in G[:12]]
Q = mat_inv(G12)
n = 12

# sanity: shortest vectors of K12* (t = 0), radius 4/3
sols, _ = fincke_pohst(Q, [F(0)] * n, F(4, 3))
nz = [v for v, m in sols if any(m)]
print("K12* vectors with 0 < norm <= 4/3:", len(nz), "norms:", sorted(set(map(str, nz))))

random.seed(20261211)
def rand_unimodular(n, steps=60):
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    for _ in range(steps):
        i, j = random.sample(range(n), 2)
        k = random.choice([-1, 1])
        for r in range(n):
            U[r][i] += k * U[r][j]  # column op
    random.shuffle(U)  # row permutation keeps |det| = 1
    return U

for name, col in (("b13", [G[i][12] for i in range(12)]), ("b14", [G[i][13] for i in range(12)]),
                  ("b13+b14", [G[i][12] + G[i][13] for i in range(12)])):
    t = col  # = G12 c_l
    U = rand_unimodular(n)
    Uf = [[F(x) for x in row] for row in U]
    Ui = mat_inv(Uf)
    assert all(x.denominator == 1 for row in Ui for x in row)
    Qp = [[sum(Uf[k][i] * sum(Q[k][l] * Uf[l][j] for l in range(n)) for k in range(n)) for j in range(n)] for i in range(n)]
    tp = matvec(Ui, t)
    sols, nodes = fincke_pohst(Qp, tp, F(1))
    vals = [v for v, _ in sols]
    mn = vals[0]
    print(name, "min", mn, float(mn), "#minimisers", vals.count(mn), "#pts<=1", len(vals), "nodes", nodes,
          "next", next(v for v in vals if v > mn))
