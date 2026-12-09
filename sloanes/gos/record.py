import sys, subprocess, json, numpy as np, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import search, score
from mpmath import mp
npy, d, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
cmd = sys.argv[4]
U = np.load(npy)
tmp = f"/tmp/geo-src/gos-live/cand_{d}x{n}.txt"
search.write_file(tmp, U)
v = score.coherence(tmp, d, n)
print("score.py:", mp.nstr(v, 15))
# refetch sources
subprocess.run(["git", "-C", "/tmp/geo-src/gos-live/official", "fetch", "-q", "origin", "+refs/pull/*/head:refs/remotes/pr/*"])
subprocess.run(["git", "-C", "/tmp/geo-src/gos-live/official", "merge", "-q", "--ff-only", "origin/main"], capture_output=True)
subprocess.run(["git", "-C", "/tmp/geo-src/gos-live/science", "pull", "-q"])
print("re-run sota.py to refresh; then compare")
