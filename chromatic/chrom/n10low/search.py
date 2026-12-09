"""usage: search.py TAG ALPHA_P ALPHA_R SECONDS SEED [rand_only]
Nelder-Mead over (a, t[8]) maximising min(sqrt7, minLayerD)/(2 sqrt(R2_est))."""
import sys, json, time, math, numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize
import core
tag, ap, ar, secs, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
alpha = (ap, ar)
NS = 40
rng = np.random.default_rng(seed)
T0 = time.time()
seedt = json.load(open('/home/user/idea-loop/prestige-geo/chrom/tried_21609_q24.json'))
t21 = np.array([float(F(x)) for x in seedt['offset_E8_coords']])
S7 = math.sqrt(7)
hist = []
nev = [0]

def f(x, ns=NS, full=False):
    a, t = x[0], x[1:]
    if a < 0.8 or a > 1.7:
        return 0.0
    B, sub = core.build(a, t, alpha=alpha)
    try:
        H, hn, _ = core.Hdata(B)
        r2, _, _ = core.Rest(H, hn, ns, seed=1)
        lD, arg = core.layerD(B, sub, H, hn, Dcap=2.7)
    except Exception as e:
        return 0.0
    nev[0] += 1
    d = min(S7, lD) / (2 * math.sqrt(r2))
    hist.append((d, x.copy(), lD, r2))
    if full:
        return d, lD, r2
    return -d

best_all = (0, None)
def log(msg):
    print(f"[{time.time()-T0:7.0f}s ev={nev[0]}] {msg}", flush=True)

starts = []
x21 = np.concatenate([[1.15], t21])
starts.append(x21)
for _ in range(6):
    starts.append(x21 + np.concatenate([[rng.normal(0, .03)], rng.normal(0, .05, 8)]))
# random-offset stage
cand = []
for _ in range(120):
    x = np.concatenate([[rng.uniform(.95, 1.5)], rng.uniform(0, 1, 8)])
    cand.append((f(x, ns=15), x))
cand.sort(key=lambda p: p[0])
log("random best (d) %.4f %.4f %.4f" % tuple(-cand[i][0] for i in range(3)))
for i in range(3):
    starts.append(cand[i][1])
rounds = 0
while time.time() - T0 < secs:
    for s in starts:
        if time.time() - T0 > secs: break
        step = 0.04 if rounds == 0 else 0.02
        sim = [s] + [s + np.eye(9)[i] * (step if i else step / 2) for i in range(9)]
        left = secs - (time.time() - T0)
        ev0 = nev[0]
        res = minimize(f, s, method='Nelder-Mead', options=dict(initial_simplex=np.array(sim), maxfev=250, xatol=1e-4, fatol=1e-5))
        log("NM start-> d=%.5f (a=%.4f)" % (-res.fun, res.x[0]))
    # next round: restart from best evaluated points
    hist.sort(key=lambda h: -h[0])
    starts = [h[1] for h in hist[:3]] + [hist[0][1] + rng.normal(0, .01, 9)]
    rounds += 1
    log("best so far d=%.5f minLD=%.5f R2=%.5f" % (hist[0][0], hist[0][2], hist[0][3]))
hist.sort(key=lambda h: -h[0])
top = []
for h in hist[:5]:
    top.append(dict(d_est=h[0], a=float(h[1][0]), t=[float(v) for v in h[1][1:]], minLayerD=h[2], R2_est=h[3], ns=NS))
json.dump(dict(alpha=alpha, seed=seed, evals=nev[0], seconds=time.time() - T0, top=top), open(f'search_{tag}.json', 'w'), indent=1)
log("done")
