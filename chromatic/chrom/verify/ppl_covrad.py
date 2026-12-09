#!/usr/bin/env python3
"""Independent exact check of a covering-radius certificate (FORMATS.md part 1), using PPL (double description,
exact integers) instead of Normaliz. Reads gram + facet vectors h from the json, builds P = {c : 2 c^T G h <= h^T G h},
enumerates ALL vertices of P with PPL, computes max c^T G c exactly, and compares the vertex set with the producer's file.
Usage: ppl_covrad.py cert.json vertices.txt.xz out.json"""
import sys, json, lzma, time
from fractions import Fraction as F
from math import lcm
import ppl
cert = json.load(open(sys.argv[1])); n = cert["n"]
G = [[F(x) for x in row] for row in (json.loads(cert["gram"].replace("'", '"')) if isinstance(cert["gram"], str) else cert["gram"])]
H = cert["facet_vectors"] if isinstance(cert["facet_vectors"], list) else json.loads(cert["facet_vectors"])
den = 1
for row in G:
    for x in row: den = lcm(den, x.denominator)
Gi = [[int(x*den) for x in row] for row in G]             # den*G integer
t0 = time.time()
x = [ppl.Variable(i) for i in range(n)]
cs = ppl.Constraint_System()
for h in H:
    Gh = [sum(Gi[i][j]*h[j] for j in range(n)) for i in range(n)]   # den*G h
    hh = sum(h[i]*Gh[i] for i in range(n))                          # den*h.h
    expr = sum((2*Gh[i])*x[i] for i in range(n))
    cs.insert(expr <= hh)
P = ppl.C_Polyhedron(cs)
gens = P.minimized_generators()
verts = set(); nonpoint = 0
for g in gens:
    if not g.is_point(): nonpoint += 1; continue
    d = int(g.divisor()); co = [int(c) for c in g.coefficients()]
    verts.add(tuple(F(c, d) for c in co))
t1 = time.time()
with open(sys.argv[3] + ".ppl_vertices.txt", "w") as fo:
    for v in verts:
        from math import lcm as _l
        D = 1
        for q in v: D = _l(D, q.denominator)
        fo.write(" ".join([str(D)] + [str(int(q*D)) for q in v]) + "\n")
print("PPL done", len(verts), "vertices in", round(t1-t0, 1), "s", flush=True)
def nrm(c): return sum(c[i]*G[i][j]*c[j] for i in range(n) for j in range(n))
R2 = max(nrm(v) for v in verts)
# producer's list
prod = set()
for line in lzma.open(sys.argv[2], "rt"):
    a = line.split()
    if not a or a[0].startswith("#"): continue
    D = int(a[0]); prod.add(tuple(F(int(c), D) for c in a[1:]))
res = dict(n_vertices_ppl=len(verts), non_point_generators=nonpoint, ppl_seconds=round(t1-t0, 1), R2_max_ppl=str(R2), R2_float=float(R2),
           R2_upper_claimed=cert["R2_upper"], claim_ok=(R2 <= F(cert["R2_upper"])), n_vertices_producer=len(prod),
           sets_equal=(verts == prod), only_ppl=len(verts-prod), only_producer=len(prod-verts))
json.dump(res, open(sys.argv[3], "w"), indent=1); print(res)
