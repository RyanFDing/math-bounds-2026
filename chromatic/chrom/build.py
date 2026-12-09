"""Reconstruct L10 / G10 (and L9) for the layer lamination of E8/2401 by an Eisenstein layer.

usage: python3 build.py TAG Q [--write]
  TAG in {28812, 21609};  Q = denominator used to round the offset coordinates (E8-basis coords).
"""
import sys, json, math, time
from fractions import Fraction as F
import numpy as np
import lat

CONF = {
    "28812": dict(alpha=(4, 2), a=F(19, 20), offset=[
        -0.15840831741164696, -0.17707367568765117, -0.02263669741537317, -0.035680156524421275,
        -0.35901916392206346, -0.3984506290492419, -0.2621978895861822, 0.08071755247199483]),
    "21609": dict(alpha=(3, 0), a=F(23, 20), offset=[
        -0.09660058310087741, -0.010401200933690962, 0.01963070132838088, 0.07761692965342604,
        0.4597241481550104, -0.25845400375018324, -0.3774959038318832, -0.25366547511064497]),
}


def construct(tag, q, tcoords=None):
    cf = CONF[tag]
    a = cf["a"]
    e8 = lat.e8_theta_vectors()                       # 8 vectors in Q(w)^4
    B8 = np.array([lat.realify(u) for u in e8])
    if tcoords is None:
        t = np.asarray(cf["offset"]) @ np.linalg.inv(B8)    # float coords of the published offset
        tq = [F(int(round(x * q)), q) for x in t]
    else:
        tq = [F(x) for x in tcoords]
    # c = sum tq_i e8_i  in Q(w)^4
    c = [lat.ZERO] * 4
    for ti, u in zip(tq, e8):
        c = lat.vadd(c, lat.vscale(ti, u))
    b9 = c + [(a, F(0))]                               # (c, a) in Q(w)^5
    b10 = lat.vmul(lat.OM, b9)                         # omega * (c, a)
    vecs = [u + [lat.ZERO] for u in e8] + [b9, b10]
    gram = lat.gram_exact(vecs)
    basis_float = np.array([lat.realify(v) for v in vecs])
    # sublattice: (3+w) on each pair (u, wu): (3+w)u = 3u + wu ; (3+w)wu = -u + 2wu
    sub = [[0] * 10 for _ in range(10)]
    for k in range(4):
        sub[2 * k][2 * k], sub[2 * k][2 * k + 1] = 3, 1
        sub[2 * k + 1][2 * k], sub[2 * k + 1][2 * k + 1] = -1, 2
    p, r = cf["alpha"]                                 # alpha = p + r w
    # alpha*b9 = p b9 + r b10 ; alpha*b10 = p b10 + r w^2 b9 = -r b9 + (p - r) b10
    sub[8][8], sub[8][9] = p, r
    sub[9][8], sub[9][9] = -r, p - r
    return dict(a=a, tq=tq, gram=gram, basis_float=basis_float, sub=sub, offset_float=cf["offset"],
                offset_rational_float=lat.realify(c))


def checks(L, tag, quick=False, starts=150):
    out = {}
    B = L["basis_float"]
    G = np.array([[float(x) for x in r] for r in L["gram"]])
    out["gram_vs_basis_err"] = float(np.abs(B @ B.T - G).max())
    sub = np.array(L["sub"], dtype=np.int64)
    out["det_sub"] = int(lat.det_frac(L["sub"]))
    out["det_gram"] = str(lat.det_frac(L["gram"]))
    a = float(L["a"])
    t0 = time.time()
    C, nr = lat.enumerate_short(B, 4 * 1.7)
    out["L10_count_norm_le_6.8"] = int(len(C))
    out["lambda1_L10"] = float(math.sqrt(nr[0]))
    out["kissing_L10"] = int((nr <= nr[0] + 1e-9).sum())
    rel = lat.voronoi_relevant(C, nr)
    out["L10_voronoi_relevant"] = int(rel.sum())
    out["L10_max_relevant_norm"] = float(nr[rel].max())
    H = (C[rel] @ B).astype(float)
    hn = nr[rel]
    out["t_enum_L10"] = round(time.time() - t0, 1)
    # G10 vectors
    t0 = time.time()
    GB = sub @ B
    bound_count = (math.sqrt(7) + 2 * math.sqrt(1.7)) ** 2
    bound = (math.sqrt(7) + 2.7) ** 2
    CG, nG = lat.enumerate_short(GB, bound)
    out["G10_count_norm_le_(sqrt7+2.7)^2"] = int(len(CG))
    out["G10_count_|v|_le_sqrt7+2sqrt1.7"] = int((nG <= bound_count + 1e-9).sum())
    out["lambda1_G10"] = float(math.sqrt(nG[0]))
    VG = CG @ GB
    best = math.inf
    rows = []
    seen = set()
    for i in range(len(CG)):
        k = tuple(CG[i].tolist())
        if tuple((-CG[i]).tolist()) in seen:
            continue
        seen.add(k)
        d, mu = lat.dist_to_cell(VG[i] / 2, H, hn)
        D = 2 * d
        rows.append((D, float(math.sqrt(nG[i])), (CG[i] @ sub).tolist()))
        best = min(best, D)
    rows.sort()
    out["min_D"] = best
    out["min_D_sq"] = best ** 2
    out["n_G10_pairs_tested"] = len(rows)
    out["smallest_D"] = [dict(D=r[0], D_sq=r[0] ** 2, norm=r[1], L10_coords=r[2]) for r in rows[:12]]
    out["n_D_within_1e-6_of_min"] = sum(1 for r in rows if r[0] <= best + 1e-6)
    hist = {}
    for r in rows:
        hist[round(r[0] ** 2, 5)] = hist.get(round(r[0] ** 2, 5), 0) + 1
    out["D_sq_histogram_pairs(first 15 distinct values: count)"] = [[k, hist[k]] for k in sorted(hist)[:15]]
    out["min_over_tested_of_|v|-2R_check"] = float(min(r[1] for r in rows))
    out["t_minD"] = round(time.time() - t0, 1)
    # covering radius
    t0 = time.time()
    r2, x, vals = lat.covering_radius_ascent(H, hn, n_starts=starts, seed=1)
    out["R2_L10_lower"] = r2
    out["diam_measured"] = 2 * math.sqrt(r2)
    out["d_measured"] = best / (2 * math.sqrt(r2))
    out["width_sq_measured"] = best ** 2 / (4 * r2)
    out["deep_hole_L10_coords"] = (x @ np.linalg.inv(B)).tolist()
    out["ascent_starts"] = starts
    out["ascent_hits_of_max"] = int(sum(1 for v in vals if v >= r2 - 1e-9))
    out["t_ascent"] = round(time.time() - t0, 1)
    if quick:
        return out
    # L9
    t0 = time.time()
    B9 = B[:9, :9].copy()            # rows 0..8 have zero 10th real coordinate
    assert np.abs(B[:9, 9]).max() == 0
    C9, n9 = lat.enumerate_short(B9, 6.72)
    out["L9_count_norm_le_6.72"] = int(len(C9))
    out["lambda1_L9"] = float(math.sqrt(n9[0]))
    rel9 = lat.voronoi_relevant(C9, n9)
    out["L9_voronoi_relevant"] = int(rel9.sum())
    out["L9_max_relevant_norm"] = float(n9[rel9].max())
    H9 = (C9[rel9] @ B9).astype(float)
    r29, x9, vals9 = lat.covering_radius_ascent(H9, n9[rel9], n_starts=starts, seed=2)
    out["R2_L9_lower"] = r29
    out["deep_hole_L9_coords"] = (x9 @ np.linalg.inv(B9)).tolist()
    out["L9_ascent_hits_of_max"] = int(sum(1 for v in vals9 if v >= r29 - 1e-9))
    out["R2_L10_upper_if_R2_L9_exact"] = r29 + a * a / 12
    out["t_L9"] = round(time.time() - t0, 1)
    return out


def fr(M):
    return [[str(F(x)) for x in r] for r in M]


if __name__ == "__main__":
    tag, q = sys.argv[1], int(sys.argv[2])
    write = "--write" in sys.argv
    quick = "--quick" in sys.argv
    L = construct(tag, q)
    res = checks(L, tag, quick=quick, starts=60 if quick else 1500)
    res["q"] = q
    res["offset_E8_coords"] = [str(x) for x in L["tq"]]
    print(json.dumps(res, indent=1))
    with open(f"/home/user/idea-loop/prestige-geo/chrom/tried_{tag}_q{q}.json", "w") as f:
        json.dump(res, f, indent=1)
    if write:
        notes = (f"Layer lamination of E8 (min norm 3, theta-construction over the tetracode, Z-basis "
                 f"u1,w u1,...,u4,w u4) by the Eisenstein layer a*Z[w], a={L['a']}. Basis of L10: rows 1-8 = "
                 f"E8 basis (x,0); row 9 = (c,a); row 10 = w*(c,a). c = sum t_i e8_i with t = "
                 f"{[str(x) for x in L['tq']]} (published float offset rounded to multiples of 1/{q} in the "
                 f"E8 basis). G10 = (3+w)E8 + Z[w]*alpha*(c,a), alpha = {CONF[tag]['alpha'][0]}+"
                 f"{CONF[tag]['alpha'][1]}w; 'sub' rows = basis of G10 in L10 coordinates. L9 = sublattice "
                 f"spanned by rows 1-9 (Gram = leading 9x9 block). Layer triangle side s = a. "
                 f"Numeric checks: see tried_{tag}_q{q}.json and SPEC.md.")
        out = dict(n=10, gram=fr(L["gram"]), sub=L["sub"], index=int(tag), notes=notes,
                   basis_float=L["basis_float"].tolist(), a=str(L["a"]),
                   offset_E8_coords=[str(x) for x in L["tq"]], numeric=res)
        with open(f"/home/user/idea-loop/prestige-geo/chrom/lattice_{tag}.json", "w") as f:
            json.dump(out, f, indent=1)
        if tag == "28812":
            g9 = [r[:9] for r in L["gram"][:9]]
            out9 = dict(n=9, gram=fr(g9), index=None,
                        notes=("L9 = {(lam + j*c, j*a): lam in E8, j in Z} = sublattice of L10 spanned by its "
                               "first 9 basis vectors; s = a = 19/20. The three edge directions of the layer "
                               "triangle give w^k * L9 (isometric, w acts on C^5 as an isometry preserving E8). "
                               "Coordinate 9 of basis_float is the layer direction (height)."),
                        basis_float=L["basis_float"][:9, :9].tolist(), a=str(L["a"]),
                        numeric={k: v for k, v in res.items() if "L9" in k})
            with open("/home/user/idea-loop/prestige-geo/chrom/lattice_L9.json", "w") as f:
                json.dump(out9, f, indent=1)
