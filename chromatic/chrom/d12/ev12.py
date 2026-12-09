"""n=12 screen: L12 = L10(28812) + Z[w] (c, a) (w acts as 120-degree rotation on each complex coordinate pair),
G12 = G10 + alpha Z[w] (c, a). Diameter bound (product type, exact route: strip lemma + 1-dim lamination lemma):
diam^2 <= U12 = 4 R10^2 + 4 a^2 / 3. Returns min D over G12 vectors with nonzero layer part (float)."""
import sys, os, json, math, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import lat
BASE = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lattice_28812.json")))
B10 = np.array(BASE["basis_float"]); S10 = np.array(BASE["sub"], dtype=np.int64)
R2_10 = 24660631 / 15595200
SQ7 = math.sqrt(7)
c3, s3 = -0.5, math.sqrt(3) / 2
ROT = np.array([[c3, s3], [-s3, c3]])     # row-vector convention: (x, y) -> (x c - y s, x s + y c)  i.e. multiply by w
def Wmat(k):
    W = np.zeros((2 * k, 2 * k))
    for i in range(k): W[2*i:2*i+2, 2*i:2*i+2] = ROT
    return W
W10, W12 = Wmat(5), Wmat(6)
# sanity: w maps L10 to L10 (integer coords)
_T = B10 @ W10 @ np.linalg.inv(B10)
assert np.abs(_T - np.round(_T)).max() < 1e-9, "w does not preserve L10 in this convention"
def bases(c, a, alpha):
    p, r = alpha
    B = np.zeros((12, 12)); B[:10, :10] = B10
    b11 = np.zeros(12); b11[:10] = np.asarray(c) @ B10; b11[10] = a
    B[10] = b11; B[11] = b11 @ W12
    S = np.zeros((12, 12), dtype=np.int64); S[:10, :10] = S10
    S[10, 10], S[10, 11] = p, r
    S[11, 10], S[11, 11] = -r, p - r
    return B, S
def evaluate(c, a, alpha, relbound=8.0, detail=False, cap=2.66):
    U = 4 * R2_10 + 4 * a * a / 3
    B, S = bases(c, a, alpha)
    C, nr = lat.enumerate_short(B, relbound)
    rel = lat.voronoi_relevant(C, nr)
    H = C[rel] @ B; hn = nr[rel]
    GB = S @ B
    CG, nG = lat.enumerate_short(GB, (SQ7 + math.sqrt(U)) ** 2)
    best = cap; rows = []; seen = set()
    for i in range(len(CG)):
        if CG[i][10] == 0 and CG[i][11] == 0: continue
        k = tuple(CG[i].tolist())
        if tuple((-CG[i]).tolist()) in seen: continue
        seen.add(k)
        if math.sqrt(nG[i]) - math.sqrt(U) >= best: continue
        v = CG[i] @ GB
        d, _ = lat.dist_to_cell(v / 2, H, hn)
        rows.append((2 * d, float(nG[i]))); best = min(best, 2 * d)
    if detail:
        rows.sort(); return best, U, rows[:8], int(rel.sum()), len(rows)
    return best, U
