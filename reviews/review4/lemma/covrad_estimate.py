#!/usr/bin/env python3
"""FLOAT ESTIMATE ONLY (not load-bearing): lower estimates of the covering radius R(L14)^2 by local maximisation of
dist(x, L14)^2 from random starts. dist is computed by exhaustive Fincke-Pohst/Schnorr-Euchner (floating point) on an
LLL-reduced basis. Local maximisation: eps-active-set ascent (direction = minus the min-norm point of the convex hull of
{p - x : p eps-nearest}, line search, eps halved on stalls), then the true (enumerated) distance is recorded. Any value found is a (float) lower bound for R^2;
the exact upper bound from the lemmas is U0/4 = 53569/14400 = 3.720069...

usage: covrad_estimate.py NSTARTS SEED OUT.json
"""
import json, sys, time, math, random
from fractions import Fraction as F
import numpy as np

ROOT = "/home/user/idea-loop/r12/records/chi14"


def lll_gram(G, delta=F(99, 100)):
    """Exact LLL on a Gram matrix (Fractions). Returns unimodular T (rows = new basis in old coords)."""
    n = len(G)
    T = [[int(i == j) for j in range(n)] for i in range(n)]

    def ip(u, v):
        return sum(u[i] * sum(G[i][j] * v[j] for j in range(n)) for i in range(n))

    def gso():
        mu = [[F(0)] * n for _ in range(n)]
        Bn = [F(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (ip(T[i], T[j]) - sum(mu[j][k] * mu[i][k] * Bn[k] for k in range(j))) / Bn[j]
            Bn[i] = ip(T[i], T[i]) - sum(mu[i][k] ** 2 * Bn[k] for k in range(i))
        return mu, Bn

    k = 1
    mu, Bn = gso()
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                T[k] = [a - q * b for a, b in zip(T[k], T[j])]
                mu, Bn = gso()
        if Bn[k] >= (delta - mu[k][k - 1] ** 2) * Bn[k - 1]:
            k += 1
        else:
            T[k], T[k - 1] = T[k - 1], T[k]
            mu, Bn = gso()
            k = max(k - 1, 1)
    return T


class Lattice:
    def __init__(self, G):
        self.n = len(G)
        T = lll_gram(G)
        Gr = [[sum(T[i][a] * G[a][b] * T[j][b] for a in range(self.n) for b in range(self.n)) for j in range(self.n)]
              for i in range(self.n)]
        self.T = np.array(T, dtype=float)
        Gf = np.array([[float(x) for x in row] for row in Gr])
        self.B = np.linalg.cholesky(Gf)  # rows = basis vectors in R^n (lower-triangular, row i uses coords 0..i)
        # For enumeration use upper-triangular R with columns... use QR of B^T: B^T = Q R, coordinates y = R c.
        Q, R = np.linalg.qr(self.B.T)
        s = np.sign(np.diag(R))
        self.R = (R.T * s).T  # make diag positive
        self.Q = Q * s
        self.Binv = np.linalg.inv(self.B)

    def near(self, x, r2):
        """All lattice points p (as R^n vectors) with |x - p|^2 <= r2 (x in R^n). Exhaustive enumeration."""
        n = self.n
        R = self.R
        t = self.Q.T @ x  # x = Q t ... lattice point B^T c = Q R c, so |x - p|^2 = |t - R c|^2
        out = []
        c = [0] * n
        # back-substitution levels n-1 .. 0
        def rec(i, rem):
            s = t[i] - sum(R[i][j] * c[j] for j in range(i + 1, n))
            rii = R[i][i]
            ctr = s / rii
            w = math.sqrt(max(rem, 0.0)) / rii
            lo = math.ceil(ctr - w - 1e-12)
            hi = math.floor(ctr + w + 1e-12)
            for ci in range(lo, hi + 1):
                d = (s - rii * ci) ** 2
                if d <= rem + 1e-12:
                    c[i] = ci
                    if i == 0:
                        out.append(list(c))
                    else:
                        rec(i - 1, rem - d)
            c[i] = 0
        rec(n - 1, r2)
        if not out:
            return np.zeros((0, n))
        C = np.array(out, dtype=float)
        return C @ self.B  # rows: lattice points in R^n

    def dist2(self, x):
        c = np.round(x @ self.Binv)
        p = c @ self.B
        r2 = float((x - p) @ (x - p)) + 1e-9
        P = self.near(x, r2)
        d = ((P - x) ** 2).sum(1)
        return float(d.min())


def minnorm(V, iters=400):
    """Approximate min-norm point of conv(rows of V) (projected gradient on the simplex weights)."""
    k = V.shape[0]
    w = np.full(k, 1.0 / k)
    M = V @ V.T
    L = max(np.linalg.eigvalsh(M)[-1], 1e-12)
    for _ in range(iters):
        w = w - (M @ w) / L
        # project onto simplex
        u = np.sort(w)[::-1]
        css = np.cumsum(u)
        r = np.nonzero(u * np.arange(1, k + 1) > (css - 1))[0][-1]
        th = (css[r] - 1) / (r + 1.0)
        w = np.maximum(w - th, 0)
    return w @ V


def ascend(L, x, rng, eps0=0.05, maxit=400):
    """eps-active-set ascent of min_p |x-p|^2: move along -minnorm(conv{p - x : p eps-active}), line search."""
    d2 = L.dist2(x)
    P = L.near(x, d2 + 1.5)
    moved = 0.0
    eps = eps0
    for it in range(maxit):
        dd = ((P - x) ** 2).sum(1)
        m = dd.min()
        act = P[dd <= m + eps] - x
        z = minnorm(act)
        zn = np.linalg.norm(z)
        if zn < 1e-10:
            eps *= 0.5
            if eps < 1e-9:
                break
            continue
        u = -z / zn
        best_s, best_v = 0.0, m
        s = 0.5
        while s > 1e-10:
            v = (((P - (x + s * u)) ** 2).sum(1)).min()
            if v > best_v + 1e-14:
                best_s, best_v = s, v
                break
            s *= 0.5
        if best_s == 0.0:
            eps *= 0.5
            if eps < 1e-9:
                break
            continue
        # try to extend the step
        while best_s * 1.5 <= 0.1:
            s2 = best_s * 1.5
            v = (((P - (x + s2 * u)) ** 2).sum(1)).min()
            if v > best_v:
                best_s, best_v = s2, v
            else:
                break
        x = x + best_s * u
        moved += best_s
        if moved > 0.1:
            # local set P must contain every lattice point that can become nearest: recompute
            d2 = L.dist2(x)
            P = L.near(x, d2 + 1.5)
            moved = 0.0
    return x, L.dist2(x)


def main():
    nst = int(sys.argv[1]); seed = int(sys.argv[2]); outp = sys.argv[3]
    lat = json.load(open(f"{ROOT}/lattice14.json"))
    G = [[F(x) for x in row] for row in lat["gram"]]
    L = Lattice(G)
    rng = np.random.default_rng(seed)
    best = []
    t0 = time.time()
    for s in range(nst):
        x = rng.random(14) @ L.B  # uniform in a fundamental parallelepiped
        xa, d2 = ascend(L, x, rng)
        best.append(d2)
        if s % 25 == 0:
            print(f"start {s} d2 {d2:.6f} max {max(best):.6f} t {time.time()-t0:.0f}s", flush=True)
    best.sort(reverse=True)
    res = {"note": "FLOAT ESTIMATE ONLY", "nstarts": nst, "seed": seed, "max_d2_found": best[0],
           "top10": best[:10], "U0_over_4": 53569 / 14400,
           "hist": np.histogram(best, bins=20)[0].tolist(), "hist_edges": np.histogram(best, bins=20)[1].tolist(),
           "seconds": time.time() - t0}
    json.dump(res, open(outp, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
