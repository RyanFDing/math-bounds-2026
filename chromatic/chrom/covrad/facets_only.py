#!/usr/bin/env python3
"""Facet file only (the first half of nmz_file.py, no Normaliz): all Voronoi-relevant vectors via covrad.relevant_vectors.
Usage: facets_only.py lattice.json outdir name"""
import sys, os, json
from fractions import Fraction as Fr
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import covrad
from gmpy2 import mpq
d = json.load(open(sys.argv[1])); out, name = sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
Gfr = [[Fr(str(x)) for x in row] for row in d["gram"]]; n = len(Gfr)
Gq = [[mpq(x.numerator, x.denominator) for x in row] for row in Gfr]
D = 1
for row in Gfr:
    for x in row: D = D*x.denominator//gcd(D, x.denominator)
rv = covrad.relevant_vectors(Gq, None); rel = rv["rel"]
print("relevant", len(rel), "all classes", rv["all_classes"], flush=True)
json.dump(dict(n=n, gram=[[str(x) for x in r] for r in Gfr], facet_vectors=[list(map(int, h)) for h in rel], gram_common_denominator=str(D),
               all_classes_covered=rv["all_classes"]), open(f"{out}/{name}.facets.json", "w"))
