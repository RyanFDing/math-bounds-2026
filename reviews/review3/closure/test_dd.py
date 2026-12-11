# review3: self-test of closure/dd.py against brute force over 9-subsets (exact Fractions), on random degenerate cones.
import random, itertools, sys
sys.path.insert(0, 'closure'); from dd import extreme_rays, rank_mod
from fractions import Fraction as F
from math import gcd
def det(M):
    M = [[F(x) for x in r] for r in M]; m = len(M); d = F(1)
    for k in range(m):
        p = next((i for i in range(k, m) if M[i][k] != 0), None)
        if p is None: return 0
        if p != k: M[k], M[p] = M[p], M[k]; d = -d
        d *= M[k][k]
        for i in range(k+1, m):
            f = M[i][k]/M[k][k]; M[i] = [x - f*y for x, y in zip(M[i], M[k])]
    return int(d)
def brute(T):
    n = 10; out = set()
    for S in itertools.combinations(range(len(T)), 9):
        M = [T[i] for i in S]
        if rank_mod(M) < 9: continue
        dvec = [(-1)**j * det([[r[c] for c in range(n) if c != j] for r in M]) for j in range(n)]
        for s in (1, -1):
            dd = [s*x for x in dvec]
            if all(sum(a*b for a, b in zip(t, dd)) >= 0 for t in T):
                g = 0
                for x in dd: g = gcd(g, x)
                out.add(tuple(x//g for x in dd))
    return out
if __name__ == "__main__":
  random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1); ok = 0; tot = 0
  for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 20):
      base = [[random.randint(-3, 3) for _ in range(10)] for _ in range(10)]
      while rank_mod(base) < 10: base = [[random.randint(-3, 3) for _ in range(10)] for _ in range(10)]
      extra = []
      for _ in range(random.randint(1, 5)):
          c = [random.choice([0, 0, 1, 1, 2, -1]) for _ in range(10)]
          if all(x == 0 for x in c): continue
          extra.append([sum(c[i]*base[i][j] for i in range(10)) for j in range(10)])
      T = base + extra; random.shuffle(T)
      try: r = set(tuple(x) for x in extreme_rays(T))
      except ValueError as e: print('skip', e); continue
      b = brute(T); tot += 1; ok += (r == b); print(trial, len(T), len(r), len(b), r == b)
  print('agree', ok, 'of', tot)
