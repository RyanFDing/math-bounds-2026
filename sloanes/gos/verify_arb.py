#!/usr/bin/env python3
"""Second, independent checker (rigorous ball arithmetic, python-flint arb, 200 bits).
Each file entry is read as an exact decimal; vectors are NOT assumed unit: the score is
max_{i<j} |<u_i,u_j>|^2 / (|u_i|^2 |u_j|^2), enclosed in a ball. Prints a certified enclosure of the coherence.
Usage: verify_arb.py d n ours.txt [sota.txt]  -> with sota: certifies ours_upper < sota_lower - 1e-8 (board rule)."""
import sys
from flint import arb, ctx
ctx.prec = 200
def load(p, d, n):
    t = [s for s in open(p).read().split()]
    assert len(t) == 2*d*n, (p, len(t))
    x = [arb(s) for s in t]
    return [[(x[i*d+k], x[d*n+i*d+k]) for k in range(d)] for i in range(n)]
def coh2(p, d, n):
    V = load(p, d, n)
    nrm = [sum(a*a + b*b for a, b in v) for v in V]
    best_lo, best_hi, arg = arb(0), arb(0), None
    hi = None
    for i in range(n):
        for j in range(i+1, n):
            re = sum(V[i][k][0]*V[j][k][0] + V[i][k][1]*V[j][k][1] for k in range(d))
            im = sum(V[i][k][0]*V[j][k][1] - V[i][k][1]*V[j][k][0] for k in range(d))
            q = (re*re + im*im)/(nrm[i]*nrm[j])
            u = q.upper(); l = q.lower()
            if hi is None or u > hi: hi = u
            if l > best_lo: best_lo = l
    return best_lo, hi
if __name__ == "__main__":
    d, n = int(sys.argv[1]), int(sys.argv[2])
    lo, hi = coh2(sys.argv[3], d, n)
    print(f"ours: coherence in [{lo.sqrt().str(20)}, {hi.sqrt().str(20)}]")
    if len(sys.argv) > 4:
        slo, shi = coh2(sys.argv[4], d, n)
        print(f"sota: coherence in [{slo.sqrt().str(20)}, {shi.sqrt().str(20)}]")
        ok = (hi.sqrt() + arb("1e-8")) < slo.sqrt()
        print("CERTIFIED: ours + 1e-8 < sota" if ok else "NOT certified")
