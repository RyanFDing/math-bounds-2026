#!/usr/bin/env python3
"""Table of ours vs SOTA for every records/gos file (best per cell): gain and % of gap to bound."""
import os, re, json, math, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from score import coherence
S = json.load(open(f"{H}/sota2/sota_all.json"))
best = {}
R = f"{H}/../records/gos"
for f in os.listdir(R):
    m = re.match(r"(\d+)x(\d+)_", f)
    if not m: continue
    d, n = int(m[1]), int(m[2]); c = float(coherence(f"{R}/{f}", d, n))
    if (d, n) not in best or c < best[(d, n)][0]: best[(d, n)] = (c, f)
rows = []
for (d, n), (c, f) in best.items():
    v = S[f"{d}x{n}"]; b = math.sqrt((n-d)/(d*(n-1)))
    if n > d*d: b = max(b, 1/math.sqrt(d), math.sqrt((2*n-d*(d+1))/((d+1)*(n-d))))
    b = max(b, v.get("lower") or 0)
    rows.append(((v["sota"]-c)/(v["sota"]-b), d, n, v["sota"], v["sota_src"], c, b, f))
rows.sort(reverse=True)
print("| cell | SOTA (source) | ours | gain | bound | % of gap |\n|---|---|---|---|---|---|")
for p, d, n, s, src, c, b, f in rows:
    print(f"| {d}x{n} | {s:.9f} ({src.split('/')[-1] if 'science' not in src else 'science '+src.split(':')[1]} @{src.split(':')[0]}) | {c:.9f} | {s-c:.6f} | {b:.8f} | {100*p:.1f}% |")
