#!/usr/bin/env python3
"""GoS search. Usage: search.py MODE d n seconds [seed]   MODE in polish|hop|sym|nbr
Vectors stored as complex array U (d x n), unit columns. Output best found to out/<d>x<n>_<mode>.npy
and prints coherence."""
import os, sys, time, json, numpy as np
from scipy.optimize import minimize, linprog
from scipy.sparse import coo_matrix
HERE = os.path.dirname(os.path.abspath(__file__))

def read_file(path, d, n):
    x = np.array([float(l) for l in open(path) if l.strip()])
    return (x[:d*n] + 1j*x[d*n:]).reshape(n, d).T.copy()
def write_file(path, U):
    d, n = U.shape
    U = U / np.linalg.norm(U, axis=0)
    x = np.concatenate([U.T.real.ravel(), U.T.imag.ravel()])
    open(path, "w").write("\n".join(f"{v:.17g}" for v in x) + "\n")
def unit(X): return X / np.linalg.norm(X, axis=0)
def coh(U):
    U = unit(U); G = np.abs(U.conj().T @ U); np.fill_diagonal(G, 0); return G.max()

# ---------- smooth LSE objective on s=|g|^2 ----------
def lse_fg(U, beta):
    """U unit columns. returns f, gradient wrt conj(U) (d x n)."""
    G = U.conj().T @ U
    S = (G.real**2 + G.imag**2); np.fill_diagonal(S, -1.0)
    m = S.max()
    E = np.exp(beta*(S-m)); np.fill_diagonal(E, 0)
    Z = E.sum()/2
    f = m + np.log(Z)/beta
    W = E/(2*Z)          # weights, sum over i<j = 1 ; symmetric, W_ij+W_ji
    # S_sum = 1/2 sum_{i!=j} (2W_ij)... : f' = sum_{i<j} w_ij s_ij with w_ij = E_ij/Z -> 1/2 sum_{i!=j} W2_ij s_ij, W2=E/Z
    W2 = E/Z
    gc = U @ (W2*G)      # d f/d conj(U) (see derivation) 
    return f, gc

def make_obj(n, d, beta):
    def fun(x):
        X = (x[:d*n] + 1j*x[d*n:]).reshape(d, n)
        r = np.linalg.norm(X, axis=0); U = X/r
        f, gc = lse_fg(U, beta)
        gc = gc - U*np.real(np.sum(U.conj()*gc, axis=0))   # tangent projection
        gc = gc/r
        g = 2*np.concatenate([gc.real.ravel(), gc.imag.ravel()])
        return f, g
    return fun

def lbfgs_ramp(U, betas=(30, 100, 300, 1000, 3000, 10000), maxiter=400):
    d, n = U.shape
    x = np.concatenate([U.real.ravel(), U.imag.ravel()])
    for b in betas:
        r = minimize(make_obj(n, d, b), x, jac=True, method="L-BFGS-B",
                     options={"maxiter": maxiter, "maxcor": 30, "ftol": 1e-15, "gtol": 1e-12})
        x = r.x
        X = (x[:d*n]+1j*x[d*n:]).reshape(d, n); X = unit(X)
        x = np.concatenate([X.real.ravel(), X.imag.ravel()])
    return X

# ---------- SLP polish on exact minimax ----------
def slp(U, iters=200, rad=2e-3, margin=0.03, tol=1e-13, verbose=False, tmax=60.0):
    t_start = time.time()
    d, n = U.shape
    U = unit(U); best = coh(U)**2
    nv = 2*d*n
    for it in range(iters):
        if time.time() - t_start > tmax: break
        G = U.conj().T @ U; S = np.abs(G)**2; np.fill_diagonal(S, 0)
        smax = S.max()
        I, J = np.where(np.triu(S >= smax - margin, 1))
        K = len(I)
        # gradients wrt real/imag of u_i, u_j (tangent-projected below)
        gi = np.conj(G[I, J])[None, :] * U[:, J]      # d/dconj(u_i) s_ij = conj(g) u_j ... g=G[i,j]=u_i^H u_j
        gj = G[I, J][None, :] * U[:, I]
        # project tangent
        gi = gi - U[:, I]*np.real(np.sum(U[:, I].conj()*gi, axis=0))
        gj = gj - U[:, J]*np.real(np.sum(U[:, J].conj()*gj, axis=0))
        rows = []; cols = []; vals = []
        ar = np.arange(K)
        for (idx, g) in ((I, gi), (J, gj)):
            for k in range(d):
                rows += [ar, ar]
                cols += [k*n + idx, d*n + k*n + idx]
                vals += [2*g[k].real, 2*g[k].imag]
        A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(K, nv)).tocsr()
        # vars: delta (nv), t ; min t s.t. S_ij + A delta - t <= 0
        from scipy.sparse import hstack, csr_matrix
        Aub = hstack([A, csr_matrix(-np.ones((K, 1)))]).tocsr()
        bub = -S[I, J]
        c = np.zeros(nv+1); c[-1] = 1
        accepted = False
        for _ in range(12):
            res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(-rad, rad)]*nv + [(None, None)], method="highs", options={"time_limit": 20.0})
            if res.status != 0: rad *= 0.5; continue
            dl = res.x[:nv]
            X = U + (dl[:d*n] + 1j*dl[d*n:]).reshape(d, n)
            Un = unit(X); c2 = coh(Un)**2
            if c2 < best - 1e-17:
                gain = best - c2; U = Un; best = c2; accepted = True
                pred = smax - res.x[-1]
                rad = min(rad*2, 0.05) if gain > 0.5*pred else rad
                break
            rad *= 0.4
        if verbose: print(it, np.sqrt(best), rad, K)
        if not accepted or rad < 1e-12: break
    return U

def full_polish(U, quick=False):
    U = lbfgs_ramp(U, betas=(300, 1000, 3000, 10000) if quick else (30, 100, 300, 1000, 3000, 10000, 30000))
    return U

# ---------- symmetric starts ----------
def sym_start(d, n, rng):
    """cyclic group of order m (m | n or m*s + r = n), g = diag(roots of unity) or perm-cycle * diag."""
    while True:
        m = int(rng.choice([2, 3, 4, 6, 8, 12, 16, 24, 48, 5, 7, 9, 11, 13, 47, 49, 41, 43]))
        s = n // m
        if s < 1: continue
        r = n - m*s
        if r > 3: continue
        break
    if rng.random() < 0.7:
        a = rng.integers(0, m, size=d)
        gd = np.exp(2j*np.pi*a/m)
        gen = lambda v: gd[:, None]*v
        P = None
    else:  # cyclic shift times clock, Heisenberg-like
        a = rng.integers(0, m, size=d)
        gd = np.exp(2j*np.pi*a/m)
        gen = lambda v: np.roll(gd[:, None]*v, 1, axis=0)
    def build(Y):  # Y d x (s+r) -> U
        seeds = Y[:, :s]; extra = Y[:, s:]
        cols = []; cur = seeds
        for k in range(m):
            cols.append(cur); cur = gen(cur)
        return np.concatenate(cols + [extra], axis=1)
    return m, s, r, build, gen

def sym_optimize(d, n, rng, sweeps=1):
    m, s, r, build, gen = sym_start(d, n, rng)
    ns = s + r
    Y = unit(rng.normal(size=(d, ns)) + 1j*rng.normal(size=(d, ns)))
    def fun_factory(beta):
        def fun(x):
            Yc = (x[:d*ns] + 1j*x[d*ns:]).reshape(d, ns)
            rr = np.linalg.norm(Yc, axis=0); Yu = Yc/rr
            U = build(Yu)
            f, gc = lse_fg(U, beta)
            # pull back: orbit col block k = g^k seed -> grad_seed += (g^k)^H gc_k ; g unitary linear (gen)
            gs = np.zeros((d, ns), complex)
            blk = gc[:, :m*s].reshape(d, m, s) if False else None
            cur = gc[:, :m*s]
            # blocks arranged [k][s]
            acc = np.zeros((d, s), complex)
            for k in range(m-1, -1, -1):
                blkk = gc[:, k*s:(k+1)*s]
                acc = blkk + ginv(acc)
            gs[:, :s] = acc
            gs[:, s:] = gc[:, m*s:]
            gs = gs - Yu*np.real(np.sum(Yu.conj()*gs, axis=0)); gs = gs/rr
            return f, 2*np.concatenate([gs.real.ravel(), gs.imag.ravel()])
        return fun
    # inverse of gen: adjoint. gen(v)=roll(gd*v) ; adjoint(w)=conj(gd)*roll(w,-1)
    probe = gen(np.eye(d, dtype=complex))
    Gm = probe  # matrix of gen
    Gh = Gm.conj().T
    def ginv(v): return Gh @ v
    x = np.concatenate([Y.real.ravel(), Y.imag.ravel()])
    for b in (30, 100, 300, 1000, 3000):
        res = minimize(fun_factory(b), x, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-15, "gtol": 1e-12})
        x = res.x
        Yc = unit((x[:d*ns]+1j*x[d*ns:]).reshape(d, ns)); x = np.concatenate([Yc.real.ravel(), Yc.imag.ravel()])
    return build(Yc), (m, s, r)

# ---------- modes ----------
def best_new_vector(U, rng, tries=40):
    d, n = U.shape
    best = None
    for _ in range(tries):
        v = unit((rng.normal(size=(d, 1)) + 1j*rng.normal(size=(d, 1))))[:, 0]
        def fun(x, beta=200.):
            z = x[:d] + 1j*x[d:]; r = np.linalg.norm(z); w = z/r
            g = U.conj().T @ w; s = np.abs(g)**2
            m = s.max(); e = np.exp(beta*(s-m)); Z = e.sum(); f = m + np.log(Z)/beta
            p = e/Z
            gc = U @ (p*np.conj(g))   # d/dconj(w) of sum p|g|^2 with g=u^H w -> sum p g^* ... conj gradient
            gc = (U @ (p*g.conj())) if False else (U * 1) @ (p*g.conj())
            gc = gc - w*np.real(np.vdot(w, gc)); gc /= r
            return f, 2*np.concatenate([gc.real, gc.imag])
        x = np.concatenate([v.real, v.imag])
        for b in (50, 200, 1000, 5000):
            res = minimize(lambda x: fun(x, b), x, jac=True, method="L-BFGS-B"); x = res.x
        z = x[:d]+1j*x[d:]; w = z/np.linalg.norm(z)
        c = np.abs(U.conj().T @ w).max()
        if best is None or c < best[0]: best = (c, w)
    return best[1]

def main():
    mode, d, n, secs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    rng = np.random.default_rng(seed)
    sota = json.load(open(f"{HERE}/sota.json"))[f"{d}x{n}"]
    target = float(sota["best"])
    inc = read_file(f"{HERE}/incumbents/{d}x{n}.txt", d, n)
    t0 = time.time(); best = (coh(inc), inc); log = []
    os.makedirs(f"{HERE}/out", exist_ok=True)
    def save():
        np.save(f"{HERE}/out/{d}x{n}_{mode}.npy", best[1])
    def report(tag):
        print(f"[{time.time()-t0:6.0f}s] {tag} best={best[0]:.12f} gap={best[0]-target:+.3e}", flush=True)
    report("start")
    if mode == "polish":
        U = slp(inc, iters=300, verbose=False); c = coh(U)
        if c < best[0]: best = (c, U)
        report("slp")
        U = full_polish(inc, quick=True); U = slp(U, iters=200); c = coh(U)
        if c < best[0]: best = (c, U)
        report("lbfgs+slp")
        save(); return
    k = 0; lastrep = t0
    nbr_src = None
    if mode == "nbr":
        cands = []
        for dn in (+1, -1):
            f = f"{HERE}/incumbents/{d}x{n+dn}.txt"
            if os.path.exists(f): cands.append((dn, read_file(f, d, n+dn)))
    while time.time() - t0 < secs:
        k += 1
        if mode == "hop":
            U = inc.copy() if rng.random() < 0.7 or best[0] >= coh(inc) else best[1].copy()
            kk = int(rng.choice([1, 1, 2, 3]))
            how = rng.random()
            if how < 0.5:
                idx = rng.choice(n, kk, replace=False)
                for i in idx: U[:, i] = unit(rng.normal(size=(d, 1)) + 1j*rng.normal(size=(d, 1)))[:, 0]
            elif how < 0.8:   # relocate vectors involved in most active pairs
                G = np.abs(U.conj().T @ U); np.fill_diagonal(G, 0)
                cnt = (G > G.max()-1e-3).sum(axis=0)
                idx = np.argsort(-cnt + rng.random(n)*0.5)[:kk]
                rest = np.delete(np.arange(n), idx)
                R = U[:, rest]
                for i in idx:
                    U[:, i] = best_new_vector(R, rng, tries=8); R = np.concatenate([R, U[:, [i]]], axis=1)
            else:             # small noise on all
                U = unit(U + 0.03*(rng.normal(size=U.shape) + 1j*rng.normal(size=U.shape)))
            U = lbfgs_ramp(U, betas=(300, 1000, 3000, 10000), maxiter=300)
        elif mode == "sym":
            U, info = sym_optimize(d, n, rng)
            c0 = coh(U)
            if c0 > target + 0.02: 
                if time.time()-lastrep > 60: report(f"sym trial {k} last {c0:.4f} {info}"); lastrep = time.time()
                continue
            U = lbfgs_ramp(U, betas=(1000, 3000, 10000), maxiter=300)
        elif mode == "nbr":
            dn, Q = cands[k % len(cands)]
            if dn > 0:   # remove the vector whose removal lowers coherence most (random tie among top 5)
                G = np.abs(Q.conj().T @ Q); np.fill_diagonal(G, 0)
                sc = []
                for i in range(Q.shape[1]):
                    m_ = np.delete(np.delete(G, i, 0), i, 1).max(); sc.append(m_)
                order = np.argsort(sc)
                i = order[(k//2) % 6] if k > 2 else order[0]
                U = np.delete(Q, i, axis=1)
            else:
                U = np.concatenate([Q, best_new_vector(Q, rng, 60)[:, None]], axis=1)
                U = unit(U + 0.01*(rng.normal(size=U.shape)+1j*rng.normal(size=U.shape)))
            U = lbfgs_ramp(U, betas=(300, 1000, 3000, 10000), maxiter=300)
        c = coh(U)
        if c < target + 2e-3 or c < best[0] + 1e-3:
            U = slp(U, iters=150); c = coh(U)
        if c < best[0] - 1e-14:
            best = (c, U); save(); report(f"improved @trial {k}")
            if mode == "hop": inc = U.copy() if c < coh(inc) else inc
        if time.time()-lastrep > 120: report(f"trial {k} last {c:.8f}"); lastrep = time.time()
    report(f"done trials={k}"); save()
if __name__ == "__main__": main()
