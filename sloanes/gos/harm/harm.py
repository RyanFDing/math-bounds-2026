#!/usr/bin/env python3
"""Harmonic frames: abelian group A = Z_{m1} x ... (order N), subset S (|S|=d, 0 in S).
Lines v_a = (e(<a,s>/m))_{s in S}, a in A; coherence mu_S = max_{a!=0} |sum_s e(a.s)|/d.
For each (d, A): exhaustive over S if C(N-1,d-1) <= LIM else annealing. Output best S per (d,A) as JSON lines.
Usage: harm.py d Nmin Nmax out.jsonl [LIM]"""
import sys, json, itertools, math, time, numpy as np
d, Nmin, Nmax, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
LIM = int(sys.argv[5]) if len(sys.argv) > 5 else 3_000_000
def factorize(n):
    f = {}; p = 2
    while p*p <= n:
        while n % p == 0: f[p] = f.get(p, 0)+1; n //= p
        p += 1
    if n > 1: f[n] = f.get(n, 0)+1
    return f
def partitions(k, maxp=None):
    if maxp is None: maxp = k
    if k == 0: yield []; return
    for p in range(min(k, maxp), 0, -1):
        for r in partitions(k-p, p): yield [p]+r
def abelian_groups(N):
    f = factorize(N); per = []
    for p, e in f.items(): per.append([[p**x for x in part] for part in partitions(e)])
    for combo in itertools.product(*per):
        comps = sorted([x for c in combo for x in c])
        yield comps
def elements(ms): return np.array(list(itertools.product(*[range(m) for m in ms])), dtype=np.int64)
def phase_matrix(ms):
    E = elements(ms); N = len(E)
    # P[a, s] = <a,s> as fraction of 1: sum a_i s_i / m_i
    P = np.zeros((N, N))
    for i, m in enumerate(ms): P += np.outer(E[:, i], E[:, i]) / m
    return np.exp(2j*np.pi*P)
def mu_batch(C, idx):     # C: N x N characters, idx: B x d indices of S -> B
    X = C[:, idx].sum(axis=2)   # N x B
    A = np.abs(X[1:]); return A.max(axis=0)/idx.shape[1]
def search(ms, rng):
    C = phase_matrix(ms); N = C.shape[0]
    tot = math.comb(N-1, d-1)
    best = (9, None)
    if tot <= LIM:
        it = itertools.combinations(range(1, N), d-1)
        while True:
            chunk = list(itertools.islice(it, 20000))
            if not chunk: break
            idx = np.concatenate([np.zeros((len(chunk), 1), np.int64), np.array(chunk)], axis=1)
            m = mu_batch(C, idx); k = int(m.argmin())
            if m[k] < best[0]: best = (float(m[k]), idx[k].tolist())
        return best, "exh", tot
    # annealing
    t0 = time.time()
    for rs in range(60):
        S = [0] + list(rng.choice(np.arange(1, N), d-1, replace=False)); cur = float(mu_batch(C, np.array([S]))[0]); T = 0.05
        for it in range(3000):
            S2 = S.copy(); i = rng.integers(1, d); S2[i] = int(rng.integers(1, N))
            if len(set(S2)) < d: continue
            v = float(mu_batch(C, np.array([S2]))[0])
            if v < cur or rng.random() < math.exp((cur-v)/T): S, cur = S2, v
            if cur < best[0]: best = (cur, sorted(S))
            T *= 0.998
    return best, "anneal", tot
rng = np.random.default_rng(1)
with open(out, "a") as f:
    for N in range(Nmin, Nmax+1):
        for ms in abelian_groups(N):
            t = time.time(); (mu, S), how, tot = search(ms, rng)
            rec = dict(d=d, N=N, group=ms, mu=mu, S=S, how=how, tot=tot, sec=round(time.time()-t, 1))
            f.write(json.dumps(rec)+"\n"); f.flush(); print(rec, flush=True)
