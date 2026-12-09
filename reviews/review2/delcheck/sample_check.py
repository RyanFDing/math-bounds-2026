"""delcheck: exact emptiness + volume (own placing triangulation) for a sample of orbit representatives.
Usage: sample_check.py classes.pkl lattice.json OUT.jsonl MODE [args]
  MODE sample NRAND SEED : NRAND random orbit reps (random.Random(SEED)) plus all cells with >= 16 points
  MODE all START STEP   : every STEP-th orbit rep starting at START (in pickle order); emptiness and placing volume
"""
import sys, os, json, pickle, time, random
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import load_lattice, ldl, enum_ball, placing_volume
t0 = time.time()
PKL, LAT, OUT, MODE = sys.argv[1:5]
n, G = load_lattice(LAT)
d, U = ldl(G)
classes = pickle.load(open(PKL, "rb"))["classes"]
keys = list(classes.keys())
if MODE == "sample":
    NR, SEED = int(sys.argv[5]), int(sys.argv[6])
    rnd = random.Random(SEED)
    sel = rnd.sample(range(len(keys)), NR)
    big = [i for i, k in enumerate(keys) if len(classes[k][1]) >= 16]
    sel = sorted(set(sel) | set(big))
    dovol = lambda pts: True
else:
    START, STEP = int(sys.argv[5]), int(sys.argv[6])
    sel = list(range(START, len(keys), STEP))
    dovol = lambda pts: True
print("selected", len(sel), flush=True)
out = open(OUT, "w")
bad = 0; nvol = 0; tot = {"inside": 0, "on": 0}
for j, i in enumerate(sel):
    k = keys[i]
    c, pts, r2, osz, vol = classes[k]
    ball = enum_ball(d, U, list(c), r2)
    inside = [y for y, q in ball if q < r2]
    on = sorted(y for y, q in ball if q == r2)
    ok_empty = (not inside) and on == sorted(pts)
    rec = {"idx": i, "npts": len(pts), "empty_ok": ok_empty, "n_inside": len(inside), "n_on": len(on)}
    if dovol(pts):
        v, ns = placing_volume(list(pts), order_seed=i)
        rec.update({"vol_stored": vol, "vol_placing": v, "n_simplices": ns, "vol_ok": v == vol}); nvol += 1
        if v != vol: bad += 1
    if not ok_empty: bad += 1
    out.write(json.dumps(rec) + "\n")
    if j % 200 == 0: print(j, i, "%.0fs" % (time.time() - t0), "bad", bad, flush=True)
print(json.dumps({"checked": len(sel), "volumes_checked": nvol, "bad": bad, "seconds": round(time.time() - t0, 1)}), flush=True)
