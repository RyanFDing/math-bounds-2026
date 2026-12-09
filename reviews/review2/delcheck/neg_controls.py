"""delcheck negative controls + overflow bound. Usage: neg_controls.py classes.pkl lattice.json"""
import sys, os, json, pickle, random
from fractions import Fraction as Fr
from math import factorial, isqrt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dc_common import load_lattice, ldl, enum_ball, placing_volume, qf, affrank
n, G = load_lattice(sys.argv[2]); d, U = ldl(G)
cl = pickle.load(open(sys.argv[1], "rb"))["classes"]
keys = list(cl); rnd = random.Random(7); res = {}
# 1. enlarged radius must reveal extra points (enumeration is not just echoing stored points)
ext = []
for i in rnd.sample(range(len(keys)), 20):
    c, pts, r2, osz, vol = cl[keys[i]]
    ext.append(len(enum_ball(d, U, list(c), r2 * Fr(3, 2))) - len(pts))
res["extra_points_at_1.5r2_min_max"] = [min(ext), max(ext)]
# 2. perturbed centre: moving c towards one vertex must break cosphericity (detected as mismatch)
det = 0
for i in rnd.sample(range(len(keys)), 20):
    c, pts, r2, osz, vol = cl[keys[i]]
    c2 = [c[j] + (pts[0][j] - c[j]) / 1000 for j in range(n)]
    ball = enum_ball(d, U, c2, r2)
    inside = [y for y, q in ball if q < r2]; on = sorted(y for y, q in ball if q == r2)
    det += int(bool(inside) or on != sorted(pts))
res["perturbed_centre_detected_of_20"] = det
# 3. dropping a vertex changes the placing volume
dv = 0
for i in rnd.sample(range(len(keys)), 20):
    c, pts, r2, osz, vol = cl[keys[i]]
    if len(pts) == n + 1 or affrank(list(pts)[1:]) < n: continue
    tried = locals().get("tried", 0) + 1
    v, _ = placing_volume(list(pts)[1:], 1)
    dv += int(v < vol)
res["dropped_vertex_volume_smaller"] = [dv, tried]
# 4. volume identity sensitivity: omitting the smallest orbit contribution
contrib = sorted(v[3] * v[4] for v in cl.values())
res["smallest_orbit_contribution"] = contrib[0]
# 5. int64 safety of deltile's B = Va @ m: Hadamard bound on facet-normal entries (9x9 minors of point differences)
mx = 0
for c, pts, r2, osz, vol in cl.values():
    p0 = pts[0]
    for p in pts[1:]:
        mx = max(mx, max(abs(a - b) for a, b in zip(p, p0)))
res["max_abs_coordinate_difference_within_a_cell"] = mx
hb = (isqrt(9 * (2 * mx) ** 2) + 1) ** 9   # differences relative to Fp[0] are <= 2mx; Hadamard bound per minor
res["hadamard_bound_normal_entry"] = hb
res["bound_on_B_entries_vs_int64"] = [hb * 10 * 40, 2**63]  # |v_i| <= 40 checked below
dd = enum_ball(d, U, [Fr(0)] * n, Fr(36, 5))
res["max_abs_short_vector_coordinate"] = max(abs(x) for y, _ in dd for x in y)
print(json.dumps(res, indent=1))
