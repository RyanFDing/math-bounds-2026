"""Screen 2: for a fixed cell (a, c), search ALL sublattices G10 = (3+w)E8 + Z g1 + Z g2 (index 2401*k) of L10:
M = layer sublattice of index k (HNF (p,q),(0,s)), glue phi: M -> E8/(3+w)E8 = F_7^4 (e1,e2 in F_7^4, 7^8 choices).
Exact over phi (vectorised) for a given cell.  usage: screen2.py cell.json out.json kmax
cell.json: {a:..., t:[8 E8 coords], R2:...}"""
import sys, json, math, time, itertools
import numpy as np
import core, lat
cell = json.load(open(sys.argv[1])); out = sys.argv[2]; kmax = int(sys.argv[3])
a, t = cell['a'], np.array(cell['t'])
B, _ = core.build(a, t)
H, hn, _ = core.Hdata(B)
R2 = cell['R2']; R = math.sqrt(R2)
S7 = math.sqrt(7)
Dmax = 2.0 * R * 1.03                      # we only care about D below this (3% over 2R)
t0 = time.time()
vb = (Dmax + 2 * R) ** 2 * 1.0001
C, nr = lat.enumerate_short(B, vb)
lay = (C[:, 8] != 0) | (C[:, 9] != 0)
C = C[lay]; nr = nr[lay]
# keep one of +-v
keep = []
seen = set()
for i, c in enumerate(C):
    if tuple(-c) in seen: continue
    seen.add(tuple(c)); keep.append(i)
C = C[keep]; nr = nr[keep]
V = C @ B
print("layer pairs", len(C), "enum time", time.time() - t0, flush=True)
# cheap lower bound  D >= 2*max_h (2 p.h - |h|^2)/(2|h|), p=v/2
hl = np.sqrt(hn)
LB = np.empty(len(C))
for s in range(0, len(C), 20000):
    P = V[s:s + 20000] / 2
    LB[s:s + 20000] = 2 * ((2 * P @ H.T - hn[None, :]) / (2 * hl[None, :])).max(1)
need = np.where(LB < Dmax)[0]
print("need exact LDP:", len(need), flush=True)
D = np.full(len(C), np.inf)
for i in need:
    d, _ = lat.dist_to_cell(V[i] / 2, H, hn)
    D[i] = 2 * d
print("D done", time.time() - t0, flush=True)
bad = np.where(D < Dmax)[0]
print("candidates with D<%.4f: %d  min D %.5f" % (Dmax, len(bad), D.min()), flush=True)
Cb, Db = C[bad], D[bad]
o = np.argsort(Db); Cb, Db = Cb[o], Db[o]
# class in F_7^4 :  x_i + 4 y_i
cls = (Cb[:, 0:8:2] + 4 * Cb[:, 1:8:2]) % 7        # (N,4)
w7 = np.array([1, 7, 49, 343])
ucode = cls @ w7
jk = Cb[:, 8:10]
# all F_7^4 digit arrays
allv = np.array(list(itertools.product(range(7), repeat=4)))[:, ::-1]   # allv[code] digits little-endian
assert (allv @ w7 == np.arange(2401)).all()

def best_for_M(p, q, s):
    """HNF rows m1=(p,q), m2=(0,s).  returns (thr_best, count_ok at thr) via threshold search.
    n1 = j/p ; n2=(k-n1 q)/s."""
    j, k = jk[:, 0], jk[:, 1]
    inM = (j % p == 0)
    n1 = np.where(inM, j // p, 0)
    rem = k - n1 * q
    inM &= (rem % s == 0)
    n2 = np.where(inM, rem // s, 0)
    idx = np.where(inM)[0]
    if len(idx) == 0:
        return float(Dmax), 2401 * 2401, None
    r1 = n1[idx] % 7; r2 = n2[idx] % 7
    uc = ucode[idx]; Dm = Db[idx]
    def feasible(thr):
        sel = Dm < thr
        if not sel.any():
            return 2401 * 2401, (0, 0)
        rr = set(zip(r1[sel].tolist(), r2[sel].tolist(), uc[sel].tolist()))
        # residues (up to sign): table bad[r]-> boolean[2401]
        tab = {}
        for a_, b_, u in rr:
            tab.setdefault((a_, b_), np.zeros(2401, bool))[u] = True
            # -v has residue -r and class -u: same constraint; normalise by also storing it
            nu = int(((-allv[u]) % 7) @ w7)
            tab.setdefault(((-a_) % 7, (-b_) % 7), np.zeros(2401, bool))[nu] = True
        total = 0; first = None
        for e1 in range(2401):
            ok = np.ones(2401, bool)
            for (a_, b_), tb in tab.items():
                wv = (a_ * allv[e1][None, :] + b_ * allv) % 7
                ok &= ~tb[wv @ w7]
                if not ok.any(): break
            c = int(ok.sum())
            if c and first is None:
                first = (e1, int(np.argmax(ok)))
            total += c
        return total, first
    lo, hi = 2.0, float(Dmax)       # find largest thr with feasible
    f_hi, fi = feasible(hi)
    if f_hi:
        return hi, f_hi, fi
    best = (None, 0, None)
    for _ in range(9):
        mid = (lo + hi) / 2
        f, fi = feasible(mid)
        if f:
            lo = mid; best = (mid, f, fi)
        else:
            hi = mid
    return lo, best[1], best[2]

res = []
for kk in range(1, kmax + 1):
    for p in range(1, kk + 1):
        if kk % p: continue
        s = kk // p
        for q in range(s):
            tt = time.time()
            thr, cnt, fi = best_for_M(p, q, s)
            thr_eff = min(thr, S7)
            dmeas = thr_eff / (2 * R)
            res.append(dict(k=kk, p=p, q=q, s=s, thr=thr, nphi=int(cnt), first_phi=fi, d_with_R2=dmeas))
            print("k=%d M=[(%d,%d),(0,%d)] thr=%.4f #phi=%s d=%.4f (%.1fs)" % (kk, p, q, s, thr, cnt, dmeas, time.time() - tt), flush=True)
            json.dump(dict(cell=cell, Dmax=Dmax, res=res), open(out, 'w'), indent=1)
