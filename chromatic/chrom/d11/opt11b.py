"""NM over (c, t): maximise margin = min(Dlayer^2, 7) - (4 R2_10 + t^2). Usage: opt11b.py m R2_10 t0 seed out iters"""
import sys, json, math, time, numpy as np
from scipy.optimize import minimize
import ev11
m, R2, t0_ = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); seed, out, iters = sys.argv[4], sys.argv[5], int(sys.argv[6])
if seed == "ivaleo":
    c_iv = np.array([0.05931985533718516, -0.030936161593456524, 0.1931845564349733, 0.15582193005048786, -0.011615594490574536,
                     0.02027286630883549, 0.01623104365894533, -0.3023144198596811, 0.15058395397447094, 0.218739395468772])
    c0 = c_iv @ np.linalg.inv(ev11.B10)
else:
    c0 = np.array(json.load(open(seed))["c"])
def f(x):
    c, t = x[:10], x[10]
    if t <= 0.3: return 10.0
    U = 4 * R2 + t * t
    D = ev11.evaluate(c, t, m, U, cap=3.0)
    return -(min(D * D, 7.0) - U)
x0 = np.append(c0, t0_); T0 = time.time()
print("start margin", -f(x0), flush=True)
r = minimize(f, x0, method="Nelder-Mead", options=dict(maxiter=iters, xatol=1e-8, fatol=1e-10, adaptive=True))
c, t = r.x[:10], r.x[10]; U = 4 * R2 + t * t; D = ev11.evaluate(c, t, m, U, cap=3.0)
res = dict(m=m, R2_10=R2, t=float(t), U=U, minD_layer=D, margin=min(D * D, 7) - U, d=min(D, math.sqrt(7)) / math.sqrt(U), c=list(map(float, c)), secs=round(time.time() - T0), nfev=r.nfev)
print(json.dumps(res), flush=True); json.dump(res, open(out, "w"), indent=1)
