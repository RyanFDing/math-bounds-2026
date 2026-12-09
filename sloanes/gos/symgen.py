#!/usr/bin/env python3
"""Structured starts from orbits of random finite MONOMIAL groups G < U(d) (phases x permutations),
optionally plus the standard basis (invariant under any monomial group), then free local refinement.
Usage: symgen.py d n seconds seed outdir
Every trial logs the group generators (phase exponents, phase order m, permutation) so winners can be rebuilt.
Writes outdir/<d>x<n>_best.npy (+ .json with group info) whenever a new best is found; prints BEAT lines
when the polished coherence is below SOTA - 1e-8."""
import os, sys, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search import unit, coh, lse_fg, lbfgs_ramp, slp
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))

def mono(ph, perm, m):
    d = len(perm); M = np.zeros((d, d), complex)
    for i in range(d): M[perm[i], i] = np.exp(2j*np.pi*ph[i]/m)   # e_i -> zeta^ph_i e_perm(i)
    return M
def key(M):
    i, j = np.unravel_index(np.argmax(np.abs(M) > 0.5), M.shape)
    j = np.nonzero(np.abs(M[:, 0]) > 0.5)[0][0]
    A = M / (M[j, 0]/abs(M[j, 0]))
    return tuple(np.round(A.real, 6).ravel()) + tuple(np.round(A.imag, 6).ravel())
def closure(gens, cap):
    d = gens[0].shape[0]; I = np.eye(d, dtype=complex)
    elems = {key(I): I}; frontier = [I]
    while frontier:
        nf = []
        for A in frontier:
            for g in gens:
                B = g @ A; k = key(B)
                if k not in elems:
                    elems[k] = B; nf.append(B)
                    if len(elems) > cap: return None
        frontier = nf
    return list(elems.values())
def rand_perm(d, rng):
    t = rng.random()
    if t < 0.25: return list(np.roll(np.arange(d), 1))                     # cyclic shift
    if t < 0.4:  return list(range(d))                                      # identity (pure diagonal)
    if t < 0.6:                                                             # affine / multiplicative maps on Z_p or Z_p*
        for p in (d, d+1):
            if all(p % q for q in range(2, int(p**0.5)+1)) and p > 2:
                a = int(rng.integers(1, p)); b = int(rng.integers(0, p)) if p == d else 0
                if p == d: return [(a*x + b) % p for x in range(d)]
                xs = list(range(1, p)); return [xs.index((a*x) % p) for x in xs]
    if t < 0.8:                                                             # product of disjoint cycles of equal length
        L = int(rng.choice([k for k in range(2, d+1) if d % k == 0]))
        P = rng.permutation(d); perm = list(range(d))
        for s in range(0, d, L):
            blk = P[s:s+L]
            for i in range(L): perm[blk[i]] = blk[(i+1) % L]
        return perm
    return list(rng.permutation(d))
def rand_group(d, rng, cap):
    for _ in range(200):
        m = int(rng.choice([2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 24]))
        ng = int(rng.choice([1, 1, 2, 2, 3]))
        info = []
        gens = []
        for _ in range(ng):
            perm = rand_perm(d, rng); ph = [int(x) for x in rng.integers(0, m, size=d)]
            gens.append(mono(ph, perm, m)); info.append(dict(perm=[int(x) for x in perm], ph=ph))
        G = closure(gens, cap)
        if G is not None and len(G) >= 2: return G, dict(m=m, gens=info, order=len(G))
    return None, None

def orbit_opt(d, n, G, k, r, useI, rng):
    """k generic orbits (seeds Y), r free vectors, + identity basis if useI. Optimise seeds with LSE ramp."""
    Gs = np.array(G)                                 # |G| x d x d
    Gh = np.conj(np.transpose(Gs, (0, 2, 1)))
    ns = k + r
    E = np.eye(d, dtype=complex)
    def build(Yu):
        seeds = Yu[:, :k]
        orb = np.einsum('gab,bs->gas', Gs, seeds)    # |G| x d x k
        cols = [orb.transpose(1, 0, 2).reshape(d, -1), Yu[:, k:]]
        if useI: cols.append(E)
        return np.concatenate(cols, axis=1)
    def fun_factory(beta):
        def fun(x):
            Yc = (x[:d*ns] + 1j*x[d*ns:]).reshape(d, ns)
            rr = np.linalg.norm(Yc, axis=0); Yu = Yc/rr
            U = build(Yu)
            f, gc = lse_fg(U, beta)
            no = len(G)*k
            gb = gc[:, :no].reshape(d, len(G), k).transpose(1, 0, 2)    # g x d x k
            gs = np.zeros((d, ns), complex)
            gs[:, :k] = np.einsum('gab,gbs->as', Gh, gb)
            gs[:, k:] = gc[:, no:no+r]
            gs = gs - Yu*np.real(np.sum(Yu.conj()*gs, axis=0)); gs = gs/rr
            return f, 2*np.concatenate([gs.real.ravel(), gs.imag.ravel()])
        return fun
    Y = unit(rng.normal(size=(d, ns)) + 1j*rng.normal(size=(d, ns)))
    x = np.concatenate([Y.real.ravel(), Y.imag.ravel()])
    for b in (30, 100, 300, 1000, 3000):
        res = minimize(fun_factory(b), x, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-15, "gtol": 1e-12})
        Yc = unit((res.x[:d*ns]+1j*res.x[d*ns:]).reshape(d, ns)); x = np.concatenate([Yc.real.ravel(), Yc.imag.ravel()])
    return build(Yc), Yc

def main():
    d, n, secs, seed, outdir = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(seed)
    S = json.load(open(f"{HERE}/sota2/sota_all.json"))[f"{d}x{n}"]; target = S["sota"]
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time(); best = (9.0, None, None); k_tr = 0; lastrep = t0
    while time.time() - t0 < secs:
        k_tr += 1
        G, info = rand_group(d, rng, cap=n)
        if G is None: continue
        o = len(G)
        opts = []
        for useI in (False, True):
            rest = n - (d if useI else 0)
            for kk in range(1, rest//o + 1):
                r = rest - kk*o
                if 0 <= r <= 3: opts.append((kk, r, useI))
        if not opts: continue
        kk, r, useI = opts[int(rng.integers(len(opts)))]
        try:
            U, Y = orbit_opt(d, n, G, kk, r, useI, rng)
        except Exception as e:
            continue
        c0 = coh(U)
        info.update(k=kk, r=r, useI=useI, sym_coh=float(c0))
        if c0 < target + 0.02 or c0 < best[0] + 0.005:
            U2 = lbfgs_ramp(U, betas=(1000, 3000, 10000), maxiter=300)
            c = coh(U2)
            if c < target + 2e-3 or c < best[0] + 1e-3:
                U2 = slp(U2, iters=150); c = coh(U2)
            if c0 < c: U2, c = U, c0
        else:
            U2, c = U, c0
        if c < best[0] - 1e-13:
            best = (c, U2, info)
            np.save(f"{outdir}/{d}x{n}_best.npy", U2)
            np.save(f"{outdir}/{d}x{n}_bestseed.npy", Y)
            json.dump(dict(coh=c, sota=target, info=info, trial=k_tr, seed=seed), open(f"{outdir}/{d}x{n}_best.json", "w"))
            tag = "BEAT" if c < target - 1e-8 else "best"
            print(f"[{time.time()-t0:6.0f}s] {tag} {d}x{n} {c:.12f} sota={target:.12f} gap={c-target:+.3e} order={o} k={kk} r={r} I={useI} m={info['m']} symcoh={c0:.6f}", flush=True)
        if time.time() - lastrep > 300:
            print(f"[{time.time()-t0:6.0f}s] trial {k_tr} best={best[0]:.10f} gap={best[0]-target:+.3e}", flush=True); lastrep = time.time()
    print(f"DONE {d}x{n} trials={k_tr} best={best[0]:.12f} sota={target:.12f} gap={best[0]-target:+.3e}", flush=True)
if __name__ == "__main__": main()
