import sys, time, random
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from walk import *
rng = np.random.default_rng(1)
t0 = time.time()
for k in range(20):
    x = rng.random(12)
    b, z, r2, it = locate(x)
    ze, r2e = exact_circum(b)
    print(k, it, round(r2, 6), str(r2e), max(t.denominator for t in ze), round(time.time()-t0, 2))
