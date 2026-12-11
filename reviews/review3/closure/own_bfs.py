# review3: OWN complete enumeration of vert(P), P = {B D + A.C >= 0} (L10_28812, 1626 rows), by breadth-first search on the graph
# of P modulo C6 = <W, -I> (W, -I are isometries of L10 permuting the rows of P, checked in lrs/mksector.py and closure/check_list.py).
# - start: one vertex (checked: in P, tight rank 10).
# - at each orbit representative v: all edges = extreme rays of the tangent cone (exact DD, dd.py; raises unless tight rank 10);
#   along each ray d the far endpoint e = v + lambda d is computed with lambda from a float ratio test and then CERTIFIED exactly:
#   e in P (all rows >= 0, exact integers) and the chosen row r has A_r.d < 0 and is tight at e (so lambda is maximal).
#   If the certification fails, lambda is recomputed by the exact ratio test over all rows.
# - endpoints are mapped to a canonical orbit key (min over the 6 images, lowest terms) and queued if new.
# Completeness: the graph of a polytope is connected (Balinski) and C6 acts on it by graph automorphisms, so the BFS on orbits
# reaches every orbit.  Output: the orbit representatives, count, exact max of x^T G x.
import sys, os, json, time, numpy as np
from fractions import Fraction as F
sys.path.insert(0, 'closure'); from common import *
from dd import extreme_rays, rank_mod
Af = A.astype(np.float64); Amax = float(np.abs(Af).max()); AMAXI = int(np.abs(A).max()); BMAXI = int(np.abs(B).max())
Wl = [list(map(int, r)) for r in W]
def images(key):
    Dv = key[0]; c = list(key[1:]); out = []
    for k in range(3):
        out.append((Dv,) + tuple(c)); out.append((Dv,) + tuple(-x for x in c))
        c = [sum(Wl[i][j]*c[j] for j in range(n)) for i in range(n)]
    return out
def canon(key): return min(images(key))
def vals_of(Dv, C):
    if max(abs(x) for x in C) * AMAXI * n + Dv * BMAXI < 2**62:
        return A @ np.array(C, dtype=np.int64) + B * Dv, True
    return np.array([BL[r]*Dv + sum(a*b for a, b in zip(AL[r], C)) for r in range(len(AL))], dtype=object), False
def endpoint_exact(Dv, Cv, vals, d):
    best = None
    for rr in range(len(AL)):
        ss = -sum(a*b for a, b in zip(AL[rr], d))
        if ss > 0:
            vr = int(vals[rr])
            if best is None or vr*best[1] < best[0]*ss: best = (vr, ss)
    if best is None: raise RuntimeError('unbounded ray: P not bounded')
    vr, s = best; return tuple(normalize(Dv*s, [c*s + vr*x for c, x in zip(Cv, d)]))
def process(v):
    """all edges at the orbit representative v; returns (status, n_rays, n_fallback, n_tight, [canonical endpoint keys])"""
    Dv = v[0]; Cv = list(v[1:])
    vals, _ = vals_of(Dv, Cv)
    tight = np.nonzero(vals == 0)[0].tolist()
    try: rays = extreme_rays([AL[r] for r in tight])
    except ValueError: return ('nonvertex', 0, 0, len(tight), [])
    valsf = vals.astype(np.float64); pos = valsf > 0; fb = 0; keys = []
    for d in rays:
        df = np.array(d, dtype=np.float64); df /= np.abs(df).max()
        Ad = Af @ df
        neg = (Ad < -1e-9 * Amax) & pos
        e = None
        if neg.any():
            ratio = np.full(len(Ad), np.inf); ratio[neg] = valsf[neg] / (-Ad[neg]); r = int(np.argmin(ratio))
            s = -sum(a*b for a, b in zip(AL[r], d))
            if s > 0:
                vr = int(vals[r]); cand = tuple(normalize(Dv*s, [c*s + vr*x for c, x in zip(Cv, d)]))
                ev, _ = vals_of(cand[0], list(cand[1:]))
                if ev.min() >= 0 and ev[r] == 0: e = cand          # exact certificate: e in P, row r tight at e, A_r.d < 0
        if e is None:
            fb += 1; e = endpoint_exact(Dv, Cv, vals, d)
        keys.append(canon(e))
    return ('ok', len(rays), fb, len(tight), keys)
def process_chunk(chunk): return [process(v) for v in chunk]
if __name__ == '__main__':
    from multiprocessing import Pool
    start = tuple(int(x) for x in sys.argv[1].split(',')); out = sys.argv[2]; NP = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    v0vals, _ = vals_of(start[0], list(start[1:]))
    assert v0vals.min() >= 0 and rank_mod([AL[r] for r in range(len(AL)) if v0vals[r] == 0]) == n, 'start is not a vertex'
    seen = {canon(start)}; allreps = [canon(start)]; frontier = [canon(start)]; level = 0
    st = dict(orbits_done=0, edges=0, fallback=0, max_tight=0, nonvertex=0, levels=0)
    t0 = time.time()
    with Pool(NP) as pool:
        while frontier:
            chunks = [frontier[i:i+100] for i in range(0, len(frontier), 100)]; nxt = []
            for res in pool.imap_unordered(process_chunk, chunks):
                for status, nr, fb, nt, keys in res:
                    st['max_tight'] = max(st['max_tight'], nt)
                    if status != 'ok': st['nonvertex'] += 1; continue
                    st['orbits_done'] += 1; st['edges'] += nr; st['fallback'] += fb
                    for k in keys:
                        if k not in seen: seen.add(k); nxt.append(k)
            allreps.extend(nxt); frontier = nxt; level += 1; st['levels'] = level
            st['sec'] = round(time.time() - t0); st['orbits_seen'] = len(seen); st['frontier'] = len(frontier); print(json.dumps(st), flush=True)
    st['orbits'] = len(allreps); st['vertices'] = 6*len(allreps)
    Q = np.array(allreps, dtype=np.int64); np.save(out, Q)
    Gf = np.array([[x/Gden for x in r] for r in GI]); Xf = Q[:, 1:] / Q[:, :1]; nf = np.einsum('ij,jk,ik->i', Xf, Gf, Xf)
    cand = np.nonzero(nf > nf.max() - 1e-9)[0]
    ex = [F(sum(int(Q[i, 1+a])*GI[a][b]*int(Q[i, 1+b]) for a in range(n) for b in range(n)), Gden*int(Q[i, 0])**2) for i in cand]
    R2 = max(ex); st['R2_exact'] = str(R2); st['R2_float'] = float(R2); st['orbits_at_max'] = sum(e == R2 for e in ex)
    st['done'] = True; print(json.dumps(st), flush=True)
