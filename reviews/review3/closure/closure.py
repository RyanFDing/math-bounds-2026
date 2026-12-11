# review3: own adjacency closure.  For every orbit representative v (vertex of P, from check_list.py) enumerate ALL edges of P at v
# exactly (extreme rays of the tangent cone {d : A_r.d >= 0, r tight at v}, by the exact DD of dd.py) and check that the other endpoint
# of each edge is in the list.  The endpoint is found by a float ratio test and then constructed EXACTLY as e = v + lambda d
# (lambda from the chosen row, exact integers) and looked up exactly; if it is not in the list, the exact ratio test over all 1626 rows
# is redone in integers and looked up again; only then is it reported missing.  A listed e on the open ray v + R_{>0} d is necessarily the
# other endpoint of that edge (e is a vertex of P on the edge's line, inside P).
# Usage: closure.py all.npy reps.npy worker nworkers out.json
import sys, json, time, numpy as np
sys.path.insert(0, 'closure'); from common import *
from dd import extreme_rays
K = np.load(sys.argv[1]); R = np.load(sys.argv[2]); w, nw = int(sys.argv[3]), int(sys.argv[4]); out = sys.argv[5]
rng = np.random.default_rng(12345); M1 = rng.integers(1, 2**63, size=n+1, dtype=np.uint64) | np.uint64(1)
def h(X): return (X.astype(np.uint64) * M1[None, :]).sum(1)
hk = h(K); order = np.argsort(hk, kind='stable'); hs = hk[order]
def present(row):
    x = np.array(row, dtype=object)
    if max(abs(int(t)) for t in row) >= 2**62: return False
    xa = np.array(row, dtype=np.int64)[None, :]; hx = h(xa)[0]; p = np.searchsorted(hs, hx)
    while p < len(hs) and hs[p] == hx:
        if (K[order[p]] == xa[0]).all(): return True
        p += 1
    return False
Af = A.astype(np.float64)
st = dict(nonvertex=0, reps=0, edges=0, missing=0, fallback=0, missing_examples=[], max_tight=0, sec=0.0)
t0 = time.time()
for ii in range(w, len(R), nw):
    v = R[ii]; Dv = int(v[0]); Cv = [int(x) for x in v[1:]]
    vals = A @ v[1:] + B * v[0]
    tight = np.nonzero(vals == 0)[0]
    T = [AL[r] for r in tight]; st['max_tight'] = max(st['max_tight'], len(T))
    try: rays = extreme_rays(T)   # raises unless the tight rows have rank 10 (rank mod p = 10 is a proof)
    except ValueError: st['nonvertex'] = st.get('nonvertex', 0) + 1; continue
    st['reps'] += 1; st['edges'] += len(rays)
    valsf = vals.astype(np.float64)
    for d in rays:
        df = np.array(d, dtype=np.float64); df /= np.abs(df).max()
        Ad = Af @ df
        neg = (Ad < -1e-9 * np.abs(Af).max()) & (vals > 0)   # tight rows have A_r.d >= 0 exactly (d in the cone)
        ratio = np.full(len(Ad), np.inf); ratio[neg] = valsf[neg] / (-Ad[neg])
        r = int(np.argmin(ratio))
        s = -sum(a*b for a, b in zip(AL[r], d))
        ok = False
        if s > 0:
            vr = int(vals[r]); e = normalize(Dv*s, [c*s + vr*dd for c, dd in zip(Cv, d)])
            ok = present(e) and e != [Dv] + Cv
        if not ok:
            st['fallback'] += 1; best = None
            for rr in range(len(AL)):
                ss = -sum(a*b for a, b in zip(AL[rr], d))
                if ss > 0:
                    vr = int(vals[rr])
                    if best is None or vr*best[1] < best[0]*ss: best = (vr, ss)
            if best is None: st['missing'] += 1; st['missing_examples'].append(('unbounded', [Dv]+Cv, d)); continue
            vr, s = best; e = normalize(Dv*s, [c*s + vr*dd for c, dd in zip(Cv, d)])
            if not (present(e) and e != [Dv] + Cv):
                st['missing'] += 1
                if len(st['missing_examples']) < 20: st['missing_examples'].append(([Dv]+Cv, [str(x) for x in e]))
    if st['reps'] % 20000 == 0:
        st['sec'] = time.time() - t0; json.dump(st, open(out, 'w'))
st['sec'] = time.time() - t0; st['done'] = True; json.dump(st, open(out, 'w'), indent=1); print(json.dumps(st))
