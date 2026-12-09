import subprocess, re, json, sys, os, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import coherence
from mpmath import mp
OFF = "/tmp/geo-src/gos-live/official"; SCI = "/tmp/geo-src/gos-live/science"
cells = [(6, n) for n in range(40, 50)] + [(5, 47)]
def git(*a): return subprocess.run(["git", "-C", OFF, *a], capture_output=True, check=True).stdout
cand = {c: [] for c in cells}
def add(c, src, path): cand[c].append((src, path))
tmp = tempfile.mkdtemp()
# board + PR heads
for ref, label in [("origin/main", "board")] + [(f"pr/{i}", f"PR#{i}") for i in range(1, 24)]:
    for d in ("CurrentBestPackings", "SubmittedPackings"):
        try: names = git("ls-tree", "--name-only", ref, d + "/").decode().split()
        except Exception: continue
        for nm in names:
            m = re.match(rf"{d}/(\d+)x(\d+)_", nm)
            if m and (int(m[1]), int(m[2])) in cand:
                p = os.path.join(tmp, f"{label.replace('#','')}_{os.path.basename(nm)}")
                open(p, "wb").write(git("show", f"{ref}:{nm}"))
                add((int(m[1]), int(m[2])), f"{label}:{nm}", p)
for root, _, fs in os.walk(SCI):
    for f in fs:
        m = re.match(r"(\d+)x(\d+)_.*\.txt$", f)
        if m and (int(m[1]), int(m[2])) in cand:
            add((int(m[1]), int(m[2])), "science:" + os.path.relpath(os.path.join(root, f), SCI), os.path.join(root, f))
out = {}
for c in cells:
    res = []
    seen = set()
    for src, p in cand[c]:
        key = open(p, "rb").read()
        try: v = coherence(p, *c)
        except Exception as e: continue
        res.append((float(v), mp.nstr(v, 15), src, p))
    res.sort()
    best = res[0]
    out[f"{c[0]}x{c[1]}"] = {"best": best[1], "source": best[2], "file": best[3],
        "all": [(r[1], r[2]) for r in res[:8]]}
    print(c, best[1], best[2], "| runner-ups:", [(r[1], r[2].split(':')[0]) for r in res[1:4]], flush=True)
json.dump(out, open("sota.json", "w"), indent=1)
