#!/usr/bin/env python3
"""Same polytope as covrad.py (inequalities from all Voronoi-relevant vectors, found by covrad.relevant_vectors),
but Normaliz writes its result to a file (WriteOutputFile) instead of returning Python lists (that conversion
was OOM-killed at 10.5 GB for the 10-dim L10). Usage: nmz_file.py lattice.json outdir name threads"""
import sys, os, json, time
from fractions import Fraction as Fr
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import covrad
from gmpy2 import mpq
import PyNormaliz
d = json.load(open(sys.argv[1])); out, name, th = sys.argv[2], sys.argv[3], int(sys.argv[4])
os.makedirs(out, exist_ok=True)
Gfr = [[Fr(str(x)) for x in row] for row in d["gram"]]; n = len(Gfr)
Gq = [[mpq(x.numerator, x.denominator) for x in row] for row in Gfr]
D = 1
for row in Gfr:
    for x in row: D = D*x.denominator//gcd(D, x.denominator)
Gi = [[int(x*D) for x in row] for row in Gfr]
rv = covrad.relevant_vectors(Gq, None); rel = rv["rel"]
print("relevant", len(rel), "all classes", rv["all_classes"], flush=True)
ineq = []
for h in rel:
    Gh = [sum(Gi[a][b]*h[b] for b in range(n)) for a in range(n)]
    hGh = sum(h[a]*Gh[a] for a in range(n))
    row = [-2*g for g in Gh] + [hGh]; g0 = 0
    for v in row: g0 = gcd(g0, v)
    ineq.append([v//g0 for v in row])
json.dump(dict(n=n, gram=[[str(x) for x in r] for r in Gfr], facet_vectors=[list(map(int, h)) for h in rel], gram_common_denominator=str(D),
               all_classes_covered=rv["all_classes"]), open(f"{out}/{name}.facets.json", "w"))
t0 = time.time()
PyNormaliz.NmzSetNumberOfNormalizThreads(th)
cone = PyNormaliz.Cone(inequalities=ineq)
cone.Compute("ExtremeRays", "SupportHyperplanes")
print("normaliz done", round(time.time()-t0, 1), "s", flush=True)
os.chdir(out); cone.WriteOutputFile(name)
print("written", flush=True)
