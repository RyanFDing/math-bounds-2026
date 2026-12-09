#!/usr/bin/env python3
"""Re-fetched SOTA for every Game of Sloanes cell: min coherence over official board (main), every PR head,
loopstudioapp/science, and (extra, reported separately) TheBenMeadows/packing-records/game-of-sloanes.
Also parses board README: board best, board lower bound, creator. Writes sota_all.json / sota_all.tsv."""
import subprocess, re, os, json, numpy as np, hashlib
SRC = "/tmp/geo-src/gos-live"; OFF = f"{SRC}/official"
def git(*a): return subprocess.run(["git", "-C", OFF, *a], capture_output=True).stdout
def coh_bytes(b, d, n):
    try: x = np.array([float(t) for t in b.decode().split()], dtype=np.longdouble)
    except Exception: return None
    if len(x) != 2*d*n: return None
    U = (x[:d*n].astype(float) + 1j*x[d*n:].astype(float)).reshape(n, d)
    U = U/np.linalg.norm(U, axis=1, keepdims=True)
    G = np.abs(U.conj() @ U.T); np.fill_diagonal(G, 0); return float(G.max())
pat = re.compile(r"(\d+)x(\d+)_?([A-Za-z0-9-]*)\.txt$")
cells = {}
def add(src, name, b):
    m = pat.search(name)
    if not m: return
    d, n = int(m[1]), int(m[2]); c = coh_bytes(b, d, n)
    if c is None: return
    cells.setdefault(f"{d}x{n}", []).append((c, src + ":" + name))
refs = ["origin/main"] + sorted([r.strip() for r in git("branch", "-r").decode().split("\n") if r.strip().startswith("pr/")], key=lambda s: int(s[3:]))
seen = set()
for ref in refs:
    for line in git("ls-tree", "-r", ref).decode().split("\n"):
        if not line.strip(): continue
        meta, path = line.split("\t"); h = meta.split()[2]
        if not path.endswith(".txt") or (h, os.path.basename(path)) in seen: continue
        seen.add((h, os.path.basename(path)))
        add(ref.replace("origin/main", "board"), path, git("cat-file", "-p", h))
for root, _, fs in os.walk(f"{SRC}/science/results/004-complex-line-packings"):
    for f in fs:
        if pat.search(f): add("science", f, open(os.path.join(root, f), "rb").read())
extra = {}
for root, _, fs in os.walk(f"{SRC}/pr-meadows/game-of-sloanes"):
    for f in fs:
        m = pat.search(f)
        if m:
            d, n = int(m[1]), int(m[2]); c = coh_bytes(open(os.path.join(root, f), "rb").read(), d, n)
            if c is not None: extra.setdefault(f"{d}x{n}", []).append((c, "meadows:" + f))
board = {}
for m in re.finditer(r"<tr><td>(\d+)</td><td>(\d+)</td><td>([\d.]+)</td><td>([\d.]+)</td><td>([^<]*)</td>", open(f"{OFF}/README.md").read()):
    board[f"{m[1]}x{m[2]}"] = dict(board_best=float(m[3]), lower=float(m[4]), creator=m[5])
out = {}
for k in sorted(set(cells) | set(board), key=lambda s: tuple(map(int, s.split("x")))):
    L = sorted(cells.get(k, [])); E = sorted(extra.get(k, []))
    out[k] = dict(board.get(k, {}), sota=L[0][0] if L else None, sota_src=L[0][1] if L else None,
                  meadows=E[0][0] if E else None, meadows_src=E[0][1] if E else None)
json.dump(out, open("sota_all.json", "w"), indent=1)
with open("sota_all.tsv", "w") as f:
    f.write("cell\tsota\tsrc\tboard\tlower\tcreator\tmeadows\n")
    for k, v in out.items():
        f.write(f"{k}\t{v['sota']}\t{v['sota_src']}\t{v.get('board_best')}\t{v.get('lower')}\t{v.get('creator')}\t{v['meadows']}\n")
print(len(out), "cells; refs", len(refs))
