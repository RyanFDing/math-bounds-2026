"""Numeric evaluator for the 11-dim lamination of the 28812 base: L11 = <L10 x {0}, (c,t)>, G11 = <G10 x {0}, m (c,t)>.
c given in L10 lattice coordinates (float). Returns min D over layer vectors (z != 0) of G11, with D(v) = 2 dist(v/2, Vor(L11))
(Vor from all Voronoi-relevant vectors of L11, float). Horizontal vectors: D11 >= D10 >= sqrt7 (V11 is inside V10 x R)."""
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import lat
BASE = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lattice_28812.json")))
B10 = np.array(BASE["basis_float"]); S10 = np.array(BASE["sub"], dtype=np.int64)
SQ7 = math.sqrt(7)

def bases(c, t, m):
    B = np.zeros((11, 11)); B[:10, :10] = B10; B[10, :10] = np.asarray(c) @ B10; B[10, 10] = t
    S = np.zeros((11, 11), dtype=np.int64); S[:10, :10] = S10; S[10, 10] = m
    return B, S

def evaluate(c, t, m, U, relbound=7.6, detail=False, cap=None):
    """U = diam^2 upper bound of the 11-dim cell. Returns min over layer v of D(v) (capped at sqrt7)."""
    B, S = bases(c, t, m)
    C, nr = lat.enumerate_short(B, relbound)
    rel = lat.voronoi_relevant(C, nr)
    H = C[rel] @ B; hn = nr[rel]
    GB = S @ B
    cut = (SQ7 + math.sqrt(U)) ** 2
    CG, nG = lat.enumerate_short(GB, cut)
    best = SQ7 if cap is None else cap; rows = []
    seen = set()
    for i in range(len(CG)):
        z = CG[i][10]
        if z == 0: continue
        k = tuple(CG[i].tolist())
        if tuple((-CG[i]).tolist()) in seen: continue
        seen.add(k)
        if math.sqrt(nG[i]) - math.sqrt(U) >= best: continue
        v = CG[i] @ GB
        d, _ = lat.dist_to_cell(v / 2, H, hn)
        D = 2 * d
        rows.append((D, float(nG[i]), int(z)))
        best = min(best, D)
    if detail:
        rows.sort(); return best, rows[:10], int(rel.sum()), len(rows)
    return best
