import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import search
from search import coh, unit, lbfgs_ramp, slp, write_file
d = 6; U48 = search.read_file("incumbents/6x48.txt", d, 48)
def greedy_del(U, k):
    while U.shape[1] > k:
        best = None
        for i in range(U.shape[1]):
            c = coh(np.delete(U, i, axis=1))
            if best is None or c < best[0]: best = (c, i)
        U = np.delete(U, best[1], axis=1)
    return U
for n in (47, 46, 45, 44):
    U = greedy_del(U48, n); c0 = coh(U)
    V = lbfgs_ramp(U, betas=(1000, 3000, 10000, 30000), maxiter=300); V = slp(V, iters=150)
    if coh(V) > c0: V = U
    c = coh(V); np.save(f"out/6x{n}_derive.npy", V)
    print(n, "deleted", c0, "polished", c, flush=True)
    if n == 47: np.save("out/6x47_derive.npy", V)
