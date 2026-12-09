"""Nelder-Mead on c (10 L10-coords) for fixed t, m: maximise min layer D. Usage: opt11.py t m R2_10 seedfile|ivaleo out.json [iters]"""
import sys, json, math, time, numpy as np
from scipy.optimize import minimize
import ev11
t, m, R2 = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
seed = sys.argv[4]; out = sys.argv[5]; iters = int(sys.argv[6]) if len(sys.argv) > 6 else 600
if seed == "ivaleo":
    c_iv = np.array([0.05931985533718516, -0.030936161593456524, 0.1931845564349733, 0.15582193005048786, -0.011615594490574536,
                     0.02027286630883549, 0.01623104365894533, -0.3023144198596811, 0.15058395397447094, 0.218739395468772])
    c0 = c_iv @ np.linalg.inv(ev11.B10)
else:
    c0 = np.array(json.load(open(seed))["c"])
U = 4 * R2 + t * t
f = lambda c: -ev11.evaluate(c, t, m, U)
t0 = time.time()
best = [f(c0), c0]
print("start", -best[0], "d", -best[0] / math.sqrt(U), flush=True)
def cb(xk):
    v = f(xk)
    if v < best[0]: best[0], best[1] = v, xk.copy()
r = minimize(f, c0, method="Nelder-Mead", options=dict(maxiter=iters, xatol=1e-7, fatol=1e-9, initial_simplex=None, adaptive=True))
if r.fun < best[0]: best = [r.fun, r.x]
D = -best[0]
res = dict(t=t, m=m, R2_10=R2, U=U, minD_layer=D, d=min(D, math.sqrt(7)) / math.sqrt(U), c=list(map(float, best[1])), secs=round(time.time() - t0))
print(json.dumps(res), flush=True)
json.dump(res, open(out, "w"), indent=1)
