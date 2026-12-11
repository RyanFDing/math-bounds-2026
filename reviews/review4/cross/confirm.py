"""Exact confirmation of a candidate Delaunay centre z (rational, lattice coordinates) of K12."""
import sys
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from common import *

G, _ = load_gram()
E = Enum(G)

def confirm(z, r2):
    """Exact: enumerate all u in Z^12 with Q(u - z) <= r2 (exhaustive: exact pruning). Returns dict."""
    pts = E.exact(z, r2)
    inside = [u for u, q in pts if q < r2]
    P = [u for u, q in pts if q == r2]
    res = {'n_inside': len(inside), 'nP': len(P), 'P': P}
    p0 = P[0] if P else None
    res['rank'] = rank_frac([[a - b for a, b in zip(p, p0)] for p in P[1:]]) if P else 0
    # dual lattice membership: G z integral
    Gz = [sum(G[i][j]*z[j] for j in range(12)) for i in range(12)]
    res['in_dual'] = all(F(t).denominator == 1 for t in Gz)
    # local max test: z in interior of conv(P)
    bary = [sum(F(p[i]) for p in P) / len(P) for i in range(12)] if P else None
    res['bary_is_z'] = (bary == list(z)) if P else False
    if len(P) == 13 and res['rank'] == 12:
        M = [[F(p[i]) for p in P] for i in range(12)] + [[F(1)]*13]
        lam = solve_frac(M, list(z) + [F(1)])
        res['bary_coords'] = lam
        res['interior'] = all(l > 0 for l in lam)
        res['on_boundary'] = (not res['interior']) and all(l >= 0 for l in lam)
    elif res['bary_is_z'] and res['rank'] == 12:
        res['interior'] = True
    else:
        res['interior'] = None   # undecided here
    return res
