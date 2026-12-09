#!/usr/bin/env python3
"""Structured starts from LARGE finite monomial groups (order up to CAP) using NON-generic orbits:
a seed lies in an eigenspace E of some group element h (or is generic), so its orbit is |G|/|Stab|.
Orbits are combined so that their sizes sum to n - r (r <= 2 free vectors); seeds optimised inside their
eigenspaces with an LSE ramp, then free LSE + SLP polish. Group families: random monomial; affine/character
groups on Z_p (d=p) and F_p* (d=p-1); PSL(2,q) permutations on PG(1,q) (d=q+1) with phases; Heisenberg.
Usage: symgen2.py d n seconds seed outdir [CAP]
Logs generators of every new best (json) so winners can be rebuilt."""
import os, sys, time, json, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search import unit, coh, lse_fg, lbfgs_ramp, slp
from symgen import mono, key, closure, rand_perm
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))

def isprime(p): return p > 1 and all(p % q for q in range(2, int(p**0.5)+1))
def pg1_perms(q):           # PSL(2,q) generators on PG(1,q) = {0..q-1, inf=q}, q prime
    def f(m):
        return [m(x) for x in range(q+1)]
    inv = lambda x: q if x == 0 else (0 if x == q else (-pow(x, q-2, q)) % q)   # x -> -1/x
    tr = lambda x: q if x == q else (x+1) % q
    a = next(g for g in range(2, q) if all(pow(g, (q-1)//r, q) != 1 for r in range(2, q) if (q-1) % r == 0 and isprime(r))) if q > 2 else 1
    sc = lambda x: q if x == q else (a*a*x) % q
    return [f(inv), f(tr), f(sc)]
def family_gens(d, rng):
    t = rng.random(); m = int(rng.choice([2, 3, 4, 6, 7, 8, 12, 14, 21, 42, 5, 10, 15, 20, 9, 18, 24, 28]))
    fam = "rand"
    if t < 0.3 and isprime(d+1):                          # F_p^*, p=d+1: additive chars, mult chars, dilations
        p = d+1; xs = list(range(1, p)); fam = "Fpstar"
        gens = []
        g = next(g for g in range(2, p) if len({pow(g, k, p) for k in range(p-1)}) == p-1)
        lg = {pow(g, k, p): k for k in range(p-1)}
        mm = int(np.lcm(p, p-1)) * int(rng.choice([1, 2]))
        choice = rng.random()
        if choice < 0.8: gens.append(mono([(mm//p)*x % mm for x in xs], list(range(d)), mm))           # diag w^x
        if rng.random() < 0.8: gens.append(mono([(mm//(p-1))*lg[x]*int(rng.integers(1, p-1)) % mm for x in xs], list(range(d)), mm))  # diag chi(x)
        if rng.random() < 0.7:
            a = int(rng.integers(2, p)); gens.append(mono([int(v) for v in rng.integers(0, 2, size=d)*0], [xs.index(a*x % p) for x in xs], mm))
        if not gens: gens.append(mono([(mm//p)*x % mm for x in xs], list(range(d)), mm))
        return gens, dict(fam=fam, m=mm)
    if t < 0.55 and isprime(d):                           # Z_p: shift, clock, multipliers, quadratic phase
        p = d; fam = "Zp"; mm = p * int(rng.choice([1, 2, 4]))
        gens = []
        if rng.random() < 0.8: gens.append(mono([0]*d, [(x+1) % p for x in range(d)], mm))
        if rng.random() < 0.8: gens.append(mono([(mm//p)*x % mm for x in range(d)], list(range(d)), mm))
        if rng.random() < 0.5: gens.append(mono([(mm//p)*int(rng.integers(1, p))*x*x % mm for x in range(d)], list(range(d)), mm))
        if rng.random() < 0.6:
            a = int(rng.integers(2, p)) if p > 2 else 1; gens.append(mono([0]*d, [(a*x) % p for x in range(d)], mm))
        if not gens: gens.append(mono([0]*d, [(x+1) % p for x in range(d)], mm))
        return gens, dict(fam=fam, m=mm)
    if t < 0.7 and isprime(d-1):                          # PSL(2,q) on q+1 points with random phases
        fam = "PSL2"; gens = []
        for P in pg1_perms(d-1):
            if rng.random() < 0.85:
                ph = [int(v) for v in rng.integers(0, m, size=d)] if rng.random() < 0.5 else [0]*d
                gens.append(mono(ph, P, m))
        if rng.random() < 0.5: gens.append(mono([int(v) for v in rng.integers(0, m, size=d)], list(range(d)), m))
        if not gens: gens.append(mono([0]*d, pg1_perms(d-1)[1], m))
        return gens, dict(fam=fam, m=m)
    ng = int(rng.choice([1, 2, 2, 3]))
    gens = [mono([int(v) for v in rng.integers(0, m, size=d)], rand_perm(d, rng), m) for _ in range(ng)]
    return gens, dict(fam=fam, m=m)

def lines_distinct(V, tol=1e-7):
    """indices of distinct lines among columns of V (unit), vectorised greedy."""
    A = np.abs(V.conj().T @ V) > 1 - tol
    keep = []; taken = np.zeros(V.shape[1], bool)
    for i in range(V.shape[1]):
        if not taken[i]: keep.append(i); taken |= A[i]
    return keep
def orbit_types(G, d, rng, maxh=40):
    """list of (B (d x k basis), reps (list of group indices giving distinct lines), size)."""
    Gs = np.array(G); types = []; seen = set()
    cand = [np.eye(d)] + [G[i] for i in rng.choice(len(G), min(maxh, len(G)), replace=False)]
    for h in cand:
        w, V = np.linalg.eig(h)
        # group eigenvalues
        used = np.zeros(d, bool)
        for i in range(d):
            if used[i]: continue
            idx = np.nonzero(np.abs(w - w[i]) < 1e-6)[0]; used[idx] = True
            B, _ = np.linalg.qr(V[:, idx])
            y = B @ (rng.normal(size=len(idx)) + 1j*rng.normal(size=len(idx))); y /= np.linalg.norm(y)
            orb = np.einsum('gab,b->ag', Gs, y)
            reps = lines_distinct(orb)
            sz = len(reps)
            k = (sz, B.shape[1])
            if k in seen: continue
            seen.add(k); types.append((B, reps, sz))
    return types
def pick_combo(types, target, rng, tries=400):
    sizes = [t[2] for t in types]
    best = None
    for _ in range(tries):
        rem = target; combo = []
        order = rng.permutation(len(types))
        for _ in range(12):
            opts = [i for i in order if sizes[i] <= rem]
            if not opts: break
            i = int(opts[int(rng.integers(len(opts)))]) if rng.random() < 0.5 else max(opts, key=lambda i: sizes[i])
            combo.append(i); rem -= sizes[i]
            if rem <= 2: break
        if rem <= 2 and rem >= 0: return combo, rem
    return None, None

def optimise(d, G, types, combo, r, rng):
    Gs = np.array(G); Gh = np.conj(np.transpose(Gs, (0, 2, 1)))
    blocks = [(types[i][0], np.array(types[i][1])) for i in combo]
    dims = [B.shape[1] for B, _ in blocks]; nz = sum(dims) + d*r
    def unpack(x):
        z = x[:nz] + 1j*x[nz:]; out = []; o = 0
        for k in dims: out.append(z[o:o+k]); o += k
        free = z[o:].reshape(d, r) if r else np.zeros((d, 0), complex)
        return out, free
    def build(ys, free):
        cols = []; vs = []
        for (B, reps), y in zip(blocks, ys):
            v = B @ y; nv = np.linalg.norm(v); v = v/nv; vs.append((v, nv))
            cols.append(np.einsum('gab,b->ag', Gs[reps], v))
        fr = free/np.linalg.norm(free, axis=0) if r else free
        return np.concatenate(cols + [fr], axis=1), vs
    def fun_factory(beta):
        def fun(x):
            ys, free = unpack(x)
            U, vs = build(ys, free)
            f, gc = lse_fg(U, beta)
            grads = []; o = 0
            for (B, reps), (v, nv) in zip(blocks, vs):
                gb = gc[:, o:o+len(reps)]; o += len(reps)
                gv = np.einsum('gab,bg->a', Gh[reps], gb)
                gv = (gv - v*np.real(np.vdot(v, gv)))/nv
                grads.append(B.conj().T @ gv)
            if r:
                gf = gc[:, o:]; fr = free/np.linalg.norm(free, axis=0)
                gf = (gf - fr*np.real(np.sum(fr.conj()*gf, axis=0)))/np.linalg.norm(free, axis=0)
                grads.append(gf.ravel())
            g = np.concatenate(grads)
            return f, 2*np.concatenate([g.real, g.imag])
        return fun
    z = rng.normal(size=nz) + 1j*rng.normal(size=nz)
    x = np.concatenate([z.real, z.imag])
    for b in (30, 100, 300, 1000, 3000):
        res = minimize(fun_factory(b), x, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-15, "gtol": 1e-12})
        x = res.x
    ys, free = unpack(x)
    U, _ = build(ys, free)
    return U

def main():
    d, n, secs, seed, outdir = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    CAP = int(sys.argv[6]) if len(sys.argv) > 6 else 1500
    rng = np.random.default_rng(seed)
    target = json.load(open(f"{HERE}/sota2/sota_all.json"))[f"{d}x{n}"]["sota"]
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time(); best = 9.0; ktr = 0; lastrep = t0; nopt = 0
    while time.time() - t0 < secs:
        ktr += 1
        gens, info = family_gens(d, rng)
        G = closure(gens, CAP)
        if G is None or len(G) < 2: continue
        types = orbit_types(G, d, rng)
        combo, r = pick_combo(types, n, rng)
        if combo is None: continue
        sizes = [types[i][2] for i in combo]
        if max(sizes) < 3: continue
        nopt += 1
        try: U = optimise(d, G, types, combo, r, rng)
        except Exception as e: print("ERR", repr(e), flush=True); continue
        if U.shape[1] != n: continue
        c0 = coh(U); c = c0
        if c0 < target + 0.02 or c0 < best + 0.005:
            U2 = lbfgs_ramp(U, betas=(1000, 3000, 10000), maxiter=300); c = coh(U2)
            if c < target + 2e-3 or c < best + 1e-3: U2 = slp(U2, iters=150); c = coh(U2)
            if c0 <= c: U2, c = U, c0
        else: U2 = U
        if c < best - 1e-13:
            best = c
            meta = dict(coh=c, sota=target, sym_coh=float(c0), order=len(G), sizes=sizes, r=r, dims=[types[i][0].shape[1] for i in combo],
                        info=info, gens=[[[float(z.real), float(z.imag)] for z in g.ravel()] for g in gens], trial=ktr, seed=seed)
            np.save(f"{outdir}/{d}x{n}_best.npy", U2); json.dump(meta, open(f"{outdir}/{d}x{n}_best.json", "w"))
            tag = "BEAT" if c < target - 1e-8 else "best"
            print(f"[{time.time()-t0:6.0f}s] {tag} {d}x{n} {c:.12f} sota={target:.12f} gap={c-target:+.3e} |G|={len(G)} fam={info['fam']} sizes={sizes} r={r} symcoh={c0:.6f}", flush=True)
        if time.time() - lastrep > 300:
            print(f"[{time.time()-t0:6.0f}s] trials {ktr} opt {nopt} best={best:.10f} gap={best-target:+.3e}", flush=True); lastrep = time.time()
    print(f"DONE {d}x{n} trials={ktr} opt={nopt} best={best:.12f} sota={target:.12f} gap={best-target:+.3e}", flush=True)
if __name__ == "__main__": main()
