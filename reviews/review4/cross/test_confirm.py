import sys, time
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from walk import *
from confirm import confirm
rng = np.random.default_rng(2)
x = rng.random(12)
b, z, r2, it = locate(x)
ze, r2e = exact_circum(b)
t0 = time.time()
r = confirm(ze, r2e)
print(time.time()-t0, {k: v for k, v in r.items() if k != 'P'}, [str(t) for t in ze])
