"""self-tests of dc_common on small cases (brute force comparisons)."""
import itertools, random, sys
from fractions import Fraction as Fr
sys.path.insert(0, __import__("os").path.dirname(__file__))
from dc_common import *
rnd = random.Random(1)
# placing volume: cube, cross-polytope, random point sets vs. known
cube = list(itertools.product([0, 1], repeat=3)); print("cube3", placing_volume(cube, 1), "expect 6")
cube4 = list(itertools.product([0, 1], repeat=4)); print("cube4", placing_volume(cube4, 2), "expect 24")
cross = [tuple(s * int(i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
print("cross4", placing_volume(cross, 3), "expect 16*1=16")  # vol = 2^4/4! -> n! vol = 16
# cospherical degenerate: 3x3 square grid corners + octagon-like in 2D
pts = [(2, 1), (1, 2), (-1, 2), (-2, 1), (-2, -1), (-1, -2), (1, -2), (2, -1)]
print("octagon", placing_volume(pts, 4), "expect", 2 * 14)  # area 14
# random 2D convex polygons via shoelace
for trial in range(200):
    P = list({(rnd.randint(-6, 6), rnd.randint(-6, 6)) for _ in range(12)})
    # hull by monotone chain
    P.sort()
    def cross2(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lo = []; 
    for p in P:
        while len(lo) >= 2 and cross2(lo[-2], lo[-1], p) <= 0: lo.pop()
        lo.append(p)
    up = []
    for p in reversed(P):
        while len(up) >= 2 and cross2(up[-2], up[-1], p) <= 0: up.pop()
        up.append(p)
    H = lo[:-1] + up[:-1]
    if len(H) < 3: continue
    area2 = abs(sum(H[i][0]*H[(i+1)%len(H)][1] - H[(i+1)%len(H)][0]*H[i][1] for i in range(len(H))))
    v, _ = placing_volume(H, trial)
    assert v == area2, (H, v, area2)
print("200 random polygons ok")
# det vs. permutation expansion
for trial in range(200):
    k = rnd.randint(1, 5); M = [[rnd.randint(-3, 3) for _ in range(k)] for _ in range(k)]
    def pdet(M):
        k = len(M); s = 0
        for perm in itertools.permutations(range(k)):
            sg = 1
            for i in range(k):
                for j in range(i+1, k):
                    if perm[i] > perm[j]: sg = -sg
            pr = 1
            for i in range(k): pr *= M[i][perm[i]]
            s += sg * pr
        return s
    assert det_bareiss(M) == pdet(M)
print("det ok")
# enum_ball vs brute force on random 4-dim forms
for trial in range(25):
    B = [[rnd.randint(-2, 2) for _ in range(4)] for _ in range(4)]
    if det_bareiss(B) == 0: continue
    G = [[Fr(sum(B[k][i]*B[k][j] for k in range(4)), 3) for j in range(4)] for i in range(4)]
    d, U = ldl(G)
    c = [Fr(rnd.randint(-50, 50), 17) for _ in range(4)]
    R = Fr(rnd.randint(1, 20), 7)
    got = sorted(enum_ball(d, U, c, R))
    import numpy as np
    Gin = np.linalg.inv(np.array([[float(x) for x in r] for r in G]))
    rng = [range(int(np.floor(float(c[i]) - (float(R) * Gin[i, i]) ** .5)) - 1, int(np.ceil(float(c[i]) + (float(R) * Gin[i, i]) ** .5)) + 2) for i in range(4)]
    br = []
    for y in itertools.product(*rng):
        z = [y[i] - c[i] for i in range(4)]
        q = qf(G, z)
        if q <= R: br.append((y, q))
    br.sort()
    assert got == br, trial
print("enum_ball ok")
