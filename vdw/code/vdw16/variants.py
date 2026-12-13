#!/usr/bin/env python3
# screen variants c'(x) = c(u*(x+a) mod N) of a cyclic colouring of Z_N: largest t such that [0,2N+t) with r colours is SAT
# when only windows of width w around the three blocks are free (satext.solve). usage: variants.py BASE r w nvar seed tmin
import sys, random, math
sys.path.insert(0, __import__('os').path.dirname(__file__))
from satext import load, solve
base = load(sys.argv[1]); r = int(sys.argv[2]); w = int(sys.argv[3]); nv = int(sys.argv[4]); rng = random.Random(int(sys.argv[5])); tmin = int(sys.argv[6])
N = len(base) // 2; s = base[:N]
units = [u for u in range(1, N) if math.gcd(u, N) == 1]
for i in range(nv):
    u = 1 if i == 0 else rng.choice(units); a = 0 if i == 0 else rng.randrange(N)
    v = [s[(u * (x + a)) % N] for x in range(N)]
    t = tmin
    while True:
        L = 2 * N + t
        free = list(range(0, t + w)) + list(range(N - w, N + t + w)) + list(range(2 * N - w, L))
        res, col, *_ = solve(v, N, r, L, free)
        if not res: break
        t += 1
    print(f'u={u} a={a} tmax={t-1}', flush=True)
