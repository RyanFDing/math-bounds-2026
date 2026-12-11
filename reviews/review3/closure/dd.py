# review3: exact double description for a pointed cone {d : T d >= 0} in Z^10 (Python integers only).
# Returns the extreme rays (primitive integer vectors).  Combinatorial adjacency test.
from math import gcd
n = 10
def _prim(v):
    g = 0
    for x in v: g = gcd(g, x)
    return [x//g for x in v] if g > 1 else v
def bareiss_adj(M):
    """Return (det, adj) of an n x n integer matrix, exactly (fraction-free Gauss-Jordan on [M | I])."""
    m = len(M); Aug = [list(M[i]) + [int(i == j) for j in range(m)] for i in range(m)]
    prev = 1; sign = 1
    for k in range(m):
        p = next((i for i in range(k, m) if Aug[i][k] != 0), None)
        if p is None: return 0, None
        if p != k: Aug[k], Aug[p] = Aug[p], Aug[k]; sign = -sign
        akk = Aug[k][k]
        for i in range(m):
            if i == k: continue
            aik = Aug[i][k]
            Aug[i] = [(akk*Aug[i][j] - aik*Aug[k][j]) // prev for j in range(2*m)]
        # rows other than k now scaled; row k kept
        for j in range(2*m): pass
        prev = akk
    # after full Gauss-Jordan Bareiss, Aug[i][i] = det for all i, right block = adj * sign-consistent
    det = Aug[m-1][m-1]
    # Bareiss Gauss-Jordan with this update: left block becomes diag(det), right block = adj(M') where M' = permuted M
    adjp = [row[m:] for row in Aug]
    return det, adjp
def rank_mod(rows, p=2305843009213693951):
    M = [[x % p for x in r] for r in rows]; rk = 0; m = len(M); ncol = len(M[0]) if M else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, m) if M[i][col]), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][col], p-2, p)
        for i in range(rk+1, m):
            if M[i][col]:
                f = M[i][col]*inv % p; M[i] = [(x - f*y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
def extreme_rays(T):
    m = len(T)
    # choose n independent rows greedily (rank mod p is a lower bound for the rational rank, so rank_p increase => independent)
    chosen = []; p = 2305843009213693951; basis = []   # incremental elimination mod p: rank_p increase => independent over Q
    for i in range(m):
        r = [x % p for x in T[i]]
        for (col, b) in basis:
            if r[col]: f = r[col]; r = [(x - f*y) % p for x, y in zip(r, b)]
        col = next((c for c in range(n) if r[c]), None)
        if col is None: continue
        inv = pow(r[col], p-2, p); r = [x*inv % p for x in r]; basis.append((col, r)); chosen.append(i)
        if len(chosen) == n: break
    T0 = [T[i] for i in chosen]
    det, adj = bareiss_adj(T0)
    # T0 * X = det*I with X = solution; compute X columns exactly by checking: we solve via adj from Gauss-Jordan
    # Gauss-Jordan Bareiss: final Aug = [det*I | X] with T0 X = det I (row operations applied to [T0 | I]); so X = det * T0^{-1}.
    X = adj
    rays = []
    for k in range(n):
        col = [X[i][k] for i in range(n)]
        if det < 0: col = [-x for x in col]
        rays.append(_prim(col))
    # verify exactly: T0 * ray_k = (positive) * e_k
    for k, r in enumerate(rays):
        v = [sum(a*b for a, b in zip(T0[i], r)) for i in range(n)]
        assert all(v[i] == 0 for i in range(n) if i != k) and v[k] > 0, 'inverse check failed'
    masks = []
    for k in range(n):
        masks.append(sum(1 << chosen[i] for i in range(n) if i != k))
    processed = set(chosen)
    for i in range(m):
        if i in processed: continue
        t = T[i]; bit = 1 << i
        vals = [sum(a*b for a, b in zip(t, r)) for r in rays]
        Pp = [j for j, v in enumerate(vals) if v > 0]; Nn = [j for j, v in enumerate(vals) if v < 0]; Z0 = [j for j, v in enumerate(vals) if v == 0]
        newr = []; newm = []
        for p in Pp:
            for q in Nn:
                Z = masks[p] & masks[q]
                if bin(Z).count('1') < n - 2: continue
                if any((masks[s] & Z) == Z for s in range(len(rays)) if s != p and s != q): continue
                r = [vals[p]*rays[q][c] - vals[q]*rays[p][c] for c in range(n)]
                newr.append(_prim(r)); newm.append(Z | bit)
        rays = [rays[j] for j in Pp] + [rays[j] for j in Z0] + newr
        masks = [masks[j] for j in Pp] + [masks[j] | bit for j in Z0] + newm
        processed.add(i)
    return rays
