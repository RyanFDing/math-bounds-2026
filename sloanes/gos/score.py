#!/usr/bin/env python3
"""Score a Game of Sloanes packing file (official format): max_{i<j}|<u_i,u_j>| after
normalising columns with mpmath at 50 digits. Usage: score.py d n file [file...]
Official board: improvement must show in the 8th decimal (>=1e-8)."""
import sys, numpy as np
from mpmath import mp, mpf, sqrt
mp.dps = 50
def load(path, d, n):
    x = [mpf(l.strip()) for l in open(path) if l.strip()]
    assert len(x) == 2*d*n, f"{path}: {len(x)} entries, expected {2*d*n}"
    re = [x[i*d:(i+1)*d] for i in range(n)]
    im = [x[d*n+i*d:d*n+(i+1)*d] for i in range(n)]
    return re, im
def coherence(path, d, n):
    re, im = load(path, d, n)
    U = []
    for i in range(n):
        nr = sqrt(sum(a*a for a in re[i]) + sum(b*b for b in im[i]))
        U.append([(re[i][k]/nr, im[i][k]/nr) for k in range(d)])
    # float prefilter picks candidate pairs, exact mpmath for those near the max
    A = np.array([[float(a)+1j*float(b) for a, b in u] for u in U])
    G = np.abs(A.conj() @ A.T); np.fill_diagonal(G, 0)
    mx = G.max(); best = mpf(0)
    for i in range(n):
        for j in range(i+1, n):
            if G[i, j] > mx-1e-9:
                r = sum(U[i][k][0]*U[j][k][0] + U[i][k][1]*U[j][k][1] for k in range(d))
                s = sum(U[i][k][1]*U[j][k][0] - U[i][k][0]*U[j][k][1] for k in range(d))
                v = sqrt(r*r + s*s)
                if v > best: best = v
    return best
if __name__ == "__main__":
    d, n = int(sys.argv[1]), int(sys.argv[2])
    for p in sys.argv[3:]:
        print(f"{mp.nstr(coherence(p, d, n), 15)}  {p}")
