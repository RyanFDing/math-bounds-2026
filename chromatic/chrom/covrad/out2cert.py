#!/usr/bin/env python3
"""Turn a Normaliz .out file (extreme rays (c_1..c_n, t) of the homogenised Voronoi polytope) into a FORMATS part-1
certificate: vertices file (lines 't c_1 ... c_n', streaming) and covrad json with the exact max of c^T G c / t^2
(float screen of all vertices, then exact comparison of every vertex within 1e-9 relative of the float max).
Usage: out2cert.py proj.out facets.json out_prefix"""
import sys, json, numpy as np
from fractions import Fraction as F
outf, facf, pre = sys.argv[1], sys.argv[2], sys.argv[3]
fac = json.load(open(facf)); n = fac["n"]
G = [[F(x) for x in r] for r in fac["gram"]]; Gf = np.array([[float(x) for x in r] for r in G])
fin = open(outf); N = None
for line in fin:
    if line.strip().endswith("extreme rays:"):
        N = int(line.split()[0]); break
assert N, "no extreme rays section"
vf = open(pre + ".vertices.txt", "w"); vf.write("# vertices: t c1..cn meaning c/t (from Normaliz extreme rays)\n")
fl = np.empty(N); cand = []; bad = 0
buf = []
def flush(buf, start):
    A = np.array([[float(v) for v in r] for r in buf])
    C = A[:, :n]/A[:, n:n+1]
    fl[start:start+len(buf)] = np.einsum('ij,jk,ik->i', C, Gf, C)
for k in range(N):
    r = [int(v) for v in fin.readline().split()]
    if r[n] <= 0: bad += 1
    vf.write(" ".join(map(str, [r[n]] + r[:n])) + "\n")
    buf.append(r)
    if len(buf) == 200000: flush(buf, k+1-len(buf)); buf = []
if buf: flush(buf, N-len(buf))
vf.close()
m = fl.max(); idx = set(np.nonzero(fl >= m*(1-1e-9))[0].tolist())
# exact pass over candidates (re-read vertex file)
best = None; cnt = 0
with open(pre + ".vertices.txt") as f:
    next(f)
    for k, line in enumerate(f):
        if k in idx:
            a = [int(v) for v in line.split()]; t, c = a[0], a[1:]
            val = sum(c[i]*G[i][j]*c[j] for i in range(n) for j in range(n))/(t*t)
            if best is None or val > best: best, cnt = val, 1
            elif val == best: cnt += 1
res = dict(n=n, gram=fac["gram"], facet_vectors=fac["facet_vectors"], vertices_file=pre.split("/")[-1] + ".vertices.txt",
           n_vertices=N, rays_with_t_le_0=bad, R2_upper=f"{best.numerator}/{best.denominator}", R2_float=float(best),
           vertices_at_max=cnt, all_classes_covered=fac.get("all_classes_covered"))
json.dump(res, open(pre + ".covrad.json", "w"))
print({k: v for k, v in res.items() if k not in ("gram", "facet_vectors")})
