#!/usr/bin/env python3
"""Neighbour cells from a structured record: (d, n0) file -> (d, n0-1) by deleting a vector, (d, n0+1) by adding
a best-fit vector, each followed by LSE + SLP polish; randomised repeats for `seconds`.
Usage: nbr.py d n0 file target_n seconds seed outdir"""
import os, sys, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search import read_file, unit, coh, lbfgs_ramp, slp, best_new_vector
H = os.path.dirname(os.path.abspath(__file__))
d, n0, f, n, secs, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(seed); os.makedirs(out, exist_ok=True)
target = json.load(open(f"{H}/sota2/sota_all.json"))[f"{d}x{n}"]["sota"]
Q = unit(read_file(f, d, n0)) if f.endswith(".txt") else unit(np.load(f))
best = 9.0; t0 = time.time(); k = 0
while time.time() - t0 < secs:
    k += 1; U = Q.copy()
    while U.shape[1] > n:
        G = np.abs(U.conj().T @ U); np.fill_diagonal(G, 0)
        sc = np.array([np.delete(np.delete(G, i, 0), i, 1).max() + 1e-3*rng.random()*(k > 1) for i in range(U.shape[1])])
        i = int(np.argsort(sc)[int(rng.integers(0, min(6, len(sc))))] if k > 1 else np.argmin(sc))
        U = np.delete(U, i, axis=1)
    while U.shape[1] < n:
        U = np.concatenate([U, best_new_vector(U, rng, 30)[:, None]], axis=1)
    if k > 1: U = unit(U + 0.01*rng.random()*(rng.normal(size=U.shape) + 1j*rng.normal(size=U.shape)))
    U = lbfgs_ramp(U, betas=(300, 1000, 3000, 10000), maxiter=300); U = slp(U, iters=200); c = coh(U)
    if c < best - 1e-13:
        best = c; np.save(f"{out}/{d}x{n}_nbr.npy", U)
        print(f"[{time.time()-t0:5.0f}s] {'BEAT' if c < target-1e-8 else 'best'} {d}x{n} from {n0}: {c:.12f} sota={target:.12f} gap={c-target:+.3e}", flush=True)
print(f"DONE {d}x{n} from {n0} trials={k} best={best:.12f} gap={best-target:+.3e}", flush=True)
