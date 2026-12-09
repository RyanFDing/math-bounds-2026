"""Screen core: build L10 / G10 float data for (a, c in E8 coords, alpha), min layer D, R estimate."""
import sys, math, time
sys.path.insert(0, '/home/user/idea-loop/prestige-geo/chrom')
import numpy as np
import lat

E8 = lat.e8_theta_vectors()
B8 = np.array([lat.realify(u) for u in E8])      # 8x8
S3 = math.sqrt(3)

def rot_w(v):
    v = np.asarray(v, float).reshape(-1, 2)
    x, y = v[:, 0], v[:, 1]
    return np.stack([-x / 2 - S3 / 2 * y, S3 / 2 * x - y / 2], 1).ravel()

def build(a, t, gens=None, alpha=(3, 1)):
    """t: 8 E8-basis coords of c. returns B (10x10 float), sub (int 10x10) for G10 = (3+w)E8 + Z[w] alpha (c,a)."""
    c = np.asarray(t, float) @ B8
    b9 = np.concatenate([c, [a, 0.0]])
    b10 = rot_w(b9)
    B = np.zeros((10, 10))
    B[:8, :8] = B8
    B[8], B[9] = b9, b10
    sub = [[0] * 10 for _ in range(10)]
    for k in range(4):
        sub[2*k][2*k], sub[2*k][2*k+1] = 3, 1
        sub[2*k+1][2*k], sub[2*k+1][2*k+1] = -1, 2
    p, r = alpha
    sub[8][8], sub[8][9] = p, r
    sub[9][8], sub[9][9] = -r, p - r
    return B, np.array(sub, dtype=np.int64)

def Hdata(B, bound=6.8):
    C, nr = lat.enumerate_short(B, bound)
    rel = lat.voronoi_relevant(C, nr)
    return (C[rel] @ B), nr[rel], len(C)

def layerD(B, sub, H, hn, Dcap=3.2, vbound=None, horiz_rows=8):
    """min D over G10 vectors with nonzero layer part. returns (minD, list of (D,coords))."""
    GB = sub @ B
    if vbound is None:
        vbound = (Dcap + 2 * 1.35) ** 2   # |v| <= D + 2R
    CG, nG = lat.enumerate_short(GB, vbound)
    # layer part nonzero: layer real coords 8,9 of v nonzero
    VG = CG @ GB
    lay = np.abs(VG[:, 8:]).max(1) > 1e-9
    best, arg, seen = 1e9, None, set()
    res = []
    for i in np.where(lay)[0]:
        k = tuple(CG[i])
        if tuple(-CG[i]) in seen:
            continue
        seen.add(k)
        d, _ = lat.dist_to_cell(VG[i] / 2, H, hn)
        res.append((2 * d, i))
        if 2 * d < best:
            best, arg = 2 * d, CG[i]
    return best, arg

def Rest(H, hn, starts, seed=0):
    r2, x, vals = lat.covering_radius_ascent(H, hn, n_starts=starts, seed=seed)
    return r2, x, vals
