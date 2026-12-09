#!/usr/bin/env python3
"""verify_cell.py d n ours.npy|ours.txt : writes records candidate txt (17 digits), extracts the SOTA file,
runs checker 1 (score.py, mpmath) and checker 2 (verify_arb.py, ball arithmetic)."""
import sys, os, json, subprocess, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from search import write_file
d, n, src = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
S = json.load(open(f"{H}/sota2/sota_all.json"))[f"{d}x{n}"]
ref, path = S["sota_src"].split(":", 1)
os.makedirs(f"{H}/sotafiles", exist_ok=True); sf = f"{H}/sotafiles/{d}x{n}_sota.txt"
if ref == "science":
    open(sf, "wb").write(open(f"/tmp/geo-src/gos-live/science/results/004-complex-line-packings/packings/{path}", "rb").read())
else:
    r = "origin/main" if ref == "board" else ref
    open(sf, "wb").write(subprocess.run(["git", "-C", "/tmp/geo-src/gos-live/official", "show", f"{r}:{path}"], capture_output=True, check=True).stdout)
if src.endswith(".npy"):
    U = np.load(src); out = f"{H}/cand/{d}x{n}_cand.txt"; os.makedirs(f"{H}/cand", exist_ok=True); write_file(out, U)
else: out = src
print("SOTA", S["sota"], S["sota_src"])
print(subprocess.run([sys.executable, f"{H}/score.py", str(d), str(n), out, sf], capture_output=True, text=True).stdout, end="")
print(subprocess.run([sys.executable, f"{H}/verify_arb.py", str(d), str(n), out, sf], capture_output=True, text=True).stdout, end="")
