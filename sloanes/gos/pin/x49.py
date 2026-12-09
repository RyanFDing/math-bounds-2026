"""6x49 from the 42 Gauss vectors + 7 new vectors (fixed 42 first, then everything free)."""
import numpy as np, sys, time
sys.path.insert(0, '.')
from search import read_file, unit, coh, lbfgs_ramp, slp
from scipy.optimize import minimize
U48 = unit(read_file('records/6x48_gauss_exact.txt', 6, 48)); F = U48[:, :42]
rng = np.random.default_rng(int(sys.argv[1])); t0 = time.time(); best = 9
while time.time() - t0 < float(sys.argv[2]):
    k = 7 if rng.random() < 0.6 else 8   # 8: keep only 41 flat
    base = F if k == 7 else np.delete(F, int(rng.integers(42)), axis=1)
    X = unit(rng.normal(size=(6, k)) + 1j*rng.normal(size=(6, k)))
    if rng.random() < 0.5: X[:, :6] = unit(np.eye(6) + 0.2*(rng.normal(size=(6, 6)) + 1j*rng.normal(size=(6, 6))))
    U = np.concatenate([base, X], axis=1)
    U = lbfgs_ramp(U, betas=(100, 300, 1000, 3000, 10000), maxiter=300); c = coh(U)
    if c < 0.468: U = slp(U, iters=200); c = coh(U)
    if c < best: best = c; np.save(f'pin/x49_{sys.argv[1]}.npy', U); print(f"[{time.time()-t0:.0f}s] {c:.12f} k={k}", flush=True)
