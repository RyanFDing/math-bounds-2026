"""Independent exact volume of conv(P) for integer points P (dim 12) by a placing triangulation
(beneath-beyond with exact predicates). Returns (normalised volume, #simplices, cone-from-z check value)."""
import numpy as np
VERB = False
from kernels import facet_normals, rank_mod


def placing_volume(P, zden=None):
    """Placing triangulation (exact). Boundary facets = sorted 12-tuples of point indices (uint8),
    oriented integer normals C (int32, exact: cofactors lifted from mod-p dets, |c_j| < p/2 by Hadamard),
    off = C.q0, oriented so that C.x - off < 0 at an interior point.  Inserting point p: the strictly
    visible facets F give simplices conv(F + p) of normalised volume C_F.p - off_F; horizon ridges are
    the ridges occurring exactly once among visible facets (boundary is a pseudomanifold)."""
    P = np.asarray(P, np.int64)
    m, d = P.shape
    if m > 128:
        raise ValueError('too many points for bitmask ridge keys')
    init = [0]
    for i in range(1, m):
        cand = init + [i]
        D = P[cand[1:]] - P[cand[0]]
        if rank_mod(D) == len(cand) - 1:
            init = cand
            if len(init) == d + 1:
                break
    if len(init) < d + 1:
        return 0, 0, None
    S = P[init].sum(axis=0)
    bitlo = np.array([(1 << i) if i < 64 else 0 for i in range(128)], dtype=np.uint64)
    bithi = np.array([(1 << (i - 64)) if i >= 64 else 0 for i in range(128)], dtype=np.uint64)

    def orient(Fn):
        Cn = facet_normals(P, Fn.astype(np.int64))
        if np.abs(Cn).max() >= 2 ** 31:
            raise OverflowError('normal entry too large for int32')
        offn = (Cn * P[Fn[:, 0]]).sum(axis=1)
        refn = Cn @ S - (d + 1) * offn
        if np.any(refn == 0):
            raise RuntimeError('reference point on a facet hyperplane')
        sgn = np.where(refn > 0, -1, 1)
        return (Cn * sgn[:, None]).astype(np.int32), offn * sgn

    F = np.array([sorted(init[:k] + init[k + 1:]) for k in range(d + 1)], np.uint8)
    C, off = orient(F)
    vol = abs(int(C[0].astype(np.int64) @ P[init[0]] - off[0]))   # facet 0 omits init[0]
    nsimp = 1
    done = set(init)
    for i in range(m):
        if i in done:
            continue
        vals = C @ P[i] - off
        vis = vals > 0
        if not vis.any():
            done.add(i)
            continue
        vol += int(vals[vis].sum())
        nsimp += int(vis.sum())
        Fv = F[vis]
        k = len(Fv)
        lo = np.bitwise_or.reduce(bitlo[Fv], axis=1)
        hi = np.bitwise_or.reduce(bithi[Fv], axis=1)
        keys = np.empty((k * d, 2), np.uint64)
        for j in range(d):
            keys[j * k:(j + 1) * k, 0] = lo ^ bitlo[Fv[:, j]]
            keys[j * k:(j + 1) * k, 1] = hi ^ bithi[Fv[:, j]]
        u, first, cnt = np.unique(keys, axis=0, return_index=True, return_counts=True)
        h = first[cnt == 1]
        jj, rr = h // k, h % k
        mask = np.ones((len(h), d), bool)
        mask[np.arange(len(h)), jj] = False
        hor = Fv[rr][mask].reshape(len(h), d - 1)
        Fn = np.sort(np.concatenate([hor, np.full((len(h), 1), i, np.uint8)], axis=1), axis=1)
        Cn, offn = orient(Fn)
        keep = ~vis
        F = np.concatenate([F[keep], Fn])
        C = np.concatenate([C[keep], Cn])
        off = np.concatenate([off[keep], offn])
        del Fv, keys, u, first, cnt, vals, vis, keep
        done.add(i)
        if VERB:
            print(i, len(F), nsimp, len(h), flush=True)
    for i in range(m):
        if np.any(C @ P[i] - off > 0):
            raise RuntimeError('point outside final hull')
    vz = None
    if zden is not None:
        a, den = zden
        a = np.asarray(a, np.int64)
        tot = int((den * off - C @ a).sum())
        vz = (tot, den)
    return vol, nsimp, vz


def _sqdist(P, G):
    X = P @ G
    nrm = (X * P).sum(axis=1)
    return nrm[:, None] + nrm[None, :] - 2 * (X @ P.T)


def find_volume_preserving_map(PA, PB, G, leaf_budget=500, node_budget=40000):
    """Search a bijection sigma: PA -> PB and an affine map x -> b0 + (x - a0) T (T rational 12x12) with
    |det T| = 1 sending every point of PA to its image in PB, all checked EXACTLY (python-flint).
    Then conv(PB) = image of conv(PA) under a volume-preserving affine map, so the volumes are equal.
    Squared distances (via the integral Gram G) are only used to prune the search."""
    import flint
    PA = np.asarray(PA, np.int64)
    PB = np.asarray(PB, np.int64)
    m, d = PA.shape
    if PB.shape != PA.shape:
        return False
    G = np.asarray(G, np.int64)
    DA = _sqdist(PA, G)
    DB = _sqdist(PB, G)
    sA = np.sort(DA, axis=1)
    sB = np.sort(DB, axis=1)
    if not np.array_equal(np.sort(DA, axis=None), np.sort(DB, axis=None)):
        return False
    # affine basis of PA (greedy)
    idx = [0]
    for i in range(1, m):
        cand = idx + [i]
        if rank_mod(PA[cand[1:]] - PA[cand[0]]) == len(cand) - 1:
            idx = cand
            if len(idx) == d + 1:
                break
    if len(idx) < d + 1:
        return False
    # candidate lists by row signature
    sigB = [sB[j].tobytes() for j in range(m)]
    candsig = [np.array([j for j in range(m) if sigB[j] == sA[i].tobytes()], np.int64) for i in idx]
    Bset = set(map(tuple, PB.tolist()))
    dA = flint.fmpz_mat((PA[idx[1:]] - PA[idx[0]]).tolist())
    detA = dA.det()
    dAq = flint.fmpq_mat(dA)
    XA = flint.fmpq_mat((PA - PA[idx[0]]).tolist())
    # coefficients of every point in the basis: XA = Y dA  => Y = XA dA^{-1}
    Y = XA * dAq.inv()
    sel = []
    stats = {'leaf': 0, 'node': 0}

    def try_leaf():
        stats['leaf'] += 1
        dB = flint.fmpz_mat((PB[sel[1:]] - PB[sel[0]]).tolist())
        if abs(int(dB.det())) != abs(int(detA)):
            return False
        img = Y * flint.fmpq_mat(dB)
        b0 = PB[sel[0]]
        seen = set()
        for r in range(m):
            row = []
            for c in range(d):
                q = img[r, c]
                if q.q != 1:
                    return False
                row.append(int(q.p) + int(b0[c]))
            t = tuple(row)
            if t not in Bset or t in seen:
                return False
            seen.add(t)
        return len(seen) == m

    def rec(t):
        stats['node'] += 1
        if stats['leaf'] > leaf_budget or stats['node'] > node_budget:
            return False
        if t == d + 1:
            return try_leaf()
        c = candsig[t]
        for s in range(t):
            c = c[DB[c, sel[s]] == DA[idx[t], idx[s]]]
        for b in c:
            if b in sel:
                continue
            sel.append(int(b))
            if rec(t + 1):
                return True
            sel.pop()
        return False

    return rec(0)
