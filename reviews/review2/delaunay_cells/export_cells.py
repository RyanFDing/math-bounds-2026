"""Export deltile.py classes.pkl to deterministic plain text.  Usage: export_cells.py classes.pkl lattice.json out.txt
(pickle is only read here, never committed.)  Lines sorted by canonical key (tuple of Fractions)."""
import sys, pickle, hashlib, json
from fractions import Fraction as Fr
pk, lat, out = sys.argv[1:4]
d = pickle.load(open(pk, 'rb'))
cl = d['classes']; grp = d['grp']
fr = lambda x: str(Fr(x))
keys = sorted(cl)
tot_osz = sum(cl[k][3] for k in keys)
sizes = {}
for k in keys: sizes[len(cl[k][1])] = sizes.get(len(cl[k][1]), 0) + 1
latsha = hashlib.sha256(open(lat, 'rb').read()).hexdigest()
with open(out, 'w', newline='\n') as f:
    w = f.write
    w("# delaunay_L10_cells v1: Delaunay cells of the lattice L10_21609 (n=10), one line per orbit representative under the group below\n")
    w("# lattice_file: chromatic/chrom/lattice_21609.json  sha256 %s\n" % latsha)
    w("# coordinates: lattice-basis coordinates (columns), Gram matrix = 'gram' in the lattice file; centres are rational, points integer\n")
    w("# group_order: %d ; group elements are integer 10x10 matrices g (acting on column vectors), rows listed row by row\n" % len(grp))
    for g in sorted(grp): w("# group_element: %s\n" % ";".join(",".join(map(str, r)) for r in g))
    w("# orbits: %d\n# classes_mod_L: %d\n# cells_by_size: %s\n" % (len(keys), tot_osz, json.dumps({str(s): n for s, n in sorted(sizes.items())})))
    w("# vor0_vertices: %d\n# volume_sum_normalised: %d (= 10! = %d)\n" % (sum(cl[k][3] * len(cl[k][1]) for k in keys), sum(cl[k][3] * cl[k][4] for k in keys), 3628800))
    w("# max_r2: %s\n" % max(cl[k][2] for k in keys))
    w("# fields (tab separated): key | centre | r2 | orbit_size | normalised_volume (10! * vol) | npoints | points (';'-separated, each ','-separated ints)\n")
    w("# key = min over group of frac(g*centre) (componentwise fractional part, lexicographic min); orbit_size = number of distinct frac(g*centre)\n")
    for k in keys:
        c, pts, r2, osz, vol = cl[k]
        w("\t".join([",".join(fr(x) for x in k), ",".join(fr(x) for x in c), fr(r2), str(osz), str(vol), str(len(pts)),
                     ";".join(",".join(map(str, p)) for p in pts)]) + "\n")
