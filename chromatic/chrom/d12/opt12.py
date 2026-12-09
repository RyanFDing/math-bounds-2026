"""NM over (c, a) maximising min(Dlayer^2, 7) - U12. Usage: opt12.py p r restarts seed out"""
import sys, json, math, time, numpy as np
from scipy.optimize import minimize
import ev12
p, r, nres, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed)
def f(x):
    a = x[10]
    if a <= 0.3 or a > 0.75: return 10.0
    D, U = ev12.evaluate(x[:10], a, (p, r))
    return -(min(D * D, 7.0) - U)
allres = []; T0 = time.time()
for k in range(nres):
    x0 = np.append(rng.uniform(-0.5, 0.5, 10), 0.68)
    rr = minimize(f, x0, method="Nelder-Mead", options=dict(maxiter=1000, xatol=1e-6, fatol=1e-8, adaptive=True))
    D, U = ev12.evaluate(rr.x[:10], rr.x[10], (p, r))
    res = dict(alpha=[p, r], restart=k, a=float(rr.x[10]), minD=D, U=U, margin=min(D * D, 7) - U, d=min(D, math.sqrt(7)) / math.sqrt(U), c=list(map(float, rr.x[:10])), secs=round(time.time() - T0))
    print(json.dumps(res), flush=True); allres.append(res)
    json.dump(sorted(allres, key=lambda z: -z["margin"]), open(out, "w"), indent=1)
