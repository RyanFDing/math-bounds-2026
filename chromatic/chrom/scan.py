import sys, json, math
import build
out = []
for q in [int(x) for x in sys.argv[2:]]:
    L = build.construct(sys.argv[1], q)
    r = build.checks(L, sys.argv[1], quick=True, starts=300)
    rec = dict(q=q, minD_sq=r["min_D_sq"], minD=r["min_D"], R2_lower=r["R2_L10_lower"], diam=r["diam_measured"],
               d=r["d_measured"], width_sq=r["width_sq_measured"], lam1=r["lambda1_L10"], nrel=r["L10_voronoi_relevant"],
               hits=r["ascent_hits_of_max"], t=[str(x) for x in L["tq"]],
               nG=r["G10_count_|v|_le_sqrt7+2sqrt1.7"], Dlist=[round(x["D_sq"],6) for x in r["smallest_D"][:6]])
    print(json.dumps(rec), flush=True)
    out.append(rec)
json.dump(out, open(f"/home/user/idea-loop/prestige-geo/chrom/scan_{sys.argv[1]}.json", "w"), indent=1)
