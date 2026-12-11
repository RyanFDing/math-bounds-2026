"""Numba kernels for verify14 (independent verifier).

Floats are used ONLY to enumerate candidates (Fincke-Pohst with an explicit safety
margin); every decision is taken on exact integers (int64 with proven bounds, or
modular determinants with a proven Hadamard bound so that the symmetric lift is exact).
"""
import numpy as np
from numba import njit

PMOD = 2147483647  # prime 2^31 - 1; products of two residues < 2^62 fit int64


@njit(cache=True)
def fp_enum(q, mu, z, B, out, cap):
    """Enumerate all integer p (length n) with
         sum_i q[i] * (p_i - z_i + sum_{j>i} mu[i,j] (p_j - z_j))^2 <= B   (float test)
    where G = R^T R, q[i] = R[i,i]^2, mu[i,j] = R[i,j]/R[i,i].
    Writes found p into out[k,:] (k < cap); returns the total count found (may exceed cap).
    The caller passes B with a safety margin; interval ends are widened by 1e-9."""
    n = q.shape[0]
    p = np.zeros(n, np.int64)
    hi = np.zeros(n, np.int64)
    c = np.zeros(n)
    part = np.zeros(n + 1)
    cnt = 0
    i = n - 1
    # init top level
    s = 0.0
    c[i] = z[i]
    rem = B
    r = np.sqrt(max(rem, 0.0) / q[i]) + 1e-9
    p[i] = np.int64(np.ceil(c[i] - r))
    hi[i] = np.int64(np.floor(c[i] + r))
    while True:
        if p[i] > hi[i]:
            i += 1
            if i == n:
                break
            p[i] += 1
            continue
        d = p[i] - c[i]
        val = part[i + 1] + q[i] * d * d
        if val > B:
            p[i] += 1
            continue
        part[i] = val
        if i == 0:
            if cnt < cap:
                for j in range(n):
                    out[cnt, j] = p[j]
            cnt += 1
            p[0] += 1
            continue
        i -= 1
        s = 0.0
        for j in range(i + 1, n):
            s += mu[i, j] * (p[j] - z[j])
        c[i] = z[i] - s
        rem = B - part[i + 1]
        r = np.sqrt(max(rem, 0.0) / q[i]) + 1e-9
        p[i] = np.int64(np.ceil(c[i] - r))
        hi[i] = np.int64(np.floor(c[i] + r))
    return cnt


@njit(cache=True)
def det_mod(M):
    """Determinant of an integer square matrix modulo PMOD (entries any int64)."""
    n = M.shape[0]
    A = np.empty((n, n), np.int64)
    for i in range(n):
        for j in range(n):
            A[i, j] = M[i, j] % PMOD
    det = 1
    for k in range(n):
        piv = -1
        for r in range(k, n):
            if A[r, k] != 0:
                piv = r
                break
        if piv < 0:
            return 0
        if piv != k:
            for j in range(n):
                t = A[k, j]
                A[k, j] = A[piv, j]
                A[piv, j] = t
            det = (PMOD - det) % PMOD
        det = (det * A[k, k]) % PMOD
        # inverse of pivot by Fermat
        inv = 1
        b = A[k, k]
        e = PMOD - 2
        while e > 0:
            if e & 1:
                inv = (inv * b) % PMOD
            b = (b * b) % PMOD
            e >>= 1
        for r in range(k + 1, n):
            if A[r, k] != 0:
                f = (A[r, k] * inv) % PMOD
                for j in range(k, n):
                    A[r, j] = (A[r, j] - f * A[k, j]) % PMOD
    return det


@njit(cache=True)
def lift(x):
    x = x % PMOD
    if x > PMOD // 2:
        return x - PMOD
    return x


@njit(cache=True)
def rank_mod(M):
    """Rank of an integer matrix modulo PMOD (a lower bound for the rational rank)."""
    m, n = M.shape
    A = np.empty((m, n), np.int64)
    for i in range(m):
        for j in range(n):
            A[i, j] = M[i, j] % PMOD
    rk = 0
    for k in range(n):
        piv = -1
        for r in range(rk, m):
            if A[r, k] != 0:
                piv = r
                break
        if piv < 0:
            continue
        for j in range(n):
            t = A[rk, j]
            A[rk, j] = A[piv, j]
            A[piv, j] = t
        inv = 1
        b = A[rk, k]
        e = PMOD - 2
        while e > 0:
            if e & 1:
                inv = (inv * b) % PMOD
            b = (b * b) % PMOD
            e >>= 1
        for r in range(rk + 1, m):
            if A[r, k] != 0:
                f = (A[r, k] * inv) % PMOD
                for j in range(k, n):
                    A[r, j] = (A[r, j] - f * A[rk, j]) % PMOD
        rk += 1
        if rk == m:
            break
    return rk


@njit(cache=True)
def facet_normals(P, F):
    """For each facet (row of index array F, 12 point indices into P (integer points, dim 12)),
    the cofactor vector c with c.(x - q0) = det[q1-q0, ..., q11-q0, x-q0]; computed mod PMOD and
    lifted (caller guarantees |c_j| < PMOD/2 by a Hadamard bound)."""
    nf = F.shape[0]
    d = P.shape[1]
    C = np.zeros((nf, d), np.int64)
    M = np.zeros((d, d), np.int64)
    for f in range(nf):
        q0 = F[f, 0]
        for r in range(d - 1):
            for j in range(d):
                M[r, j] = P[F[f, r + 1], j] - P[q0, j]
        for jj in range(d):
            for j in range(d):
                M[d - 1, j] = 0
            M[d - 1, jj] = 1
            C[f, jj] = lift(det_mod(M))
    return C


@njit(cache=True)
def batch_centres(Ri_q, Ri_mu, Gint, A, den, r2num, r2den, margin, maxpts, PTS, NP, BAD, DET, NCAND):
    """For each centre z = A[k]/den: enumerate lattice points p with float |p-z|^2 <= r2 + margin,
    then decide exactly in int64: y = den*p - A[k], Q = y^T Gint y, exact |p-z|^2 = Q/den^2.
    BAD[k] = 1 if some p has |p-z|^2 < r2 (exact) or the candidate buffer overflowed.
    PTS[k,:NP[k]] = points with |p-z|^2 = r2 exactly.  If NP[k] == 13: DET[k] = det(p_i - p_0) lifted mod PMOD."""
    N = A.shape[0]
    n = A.shape[1]
    B = r2num / r2den + margin
    cap = 4096
    out = np.zeros((cap, n), np.int64)
    z = np.zeros(n)
    y = np.zeros(n, np.int64)
    M = np.zeros((n, n), np.int64)
    target = r2num * den * den  # compare Q * r2den with r2num * den^2
    for k in range(N):
        for j in range(n):
            z[j] = A[k, j] / den
        cnt = fp_enum(Ri_q, Ri_mu, z, B, out, cap)
        NCAND[k] = cnt
        if cnt > cap:
            BAD[k] = 2
            continue
        npk = 0
        for t in range(cnt):
            for j in range(n):
                y[j] = den * out[t, j] - A[k, j]
            Q = 0
            for i in range(n):
                s = 0
                for j in range(n):
                    s += Gint[i, j] * y[j]
                Q += y[i] * s
            lhs = Q * r2den
            if lhs < target:
                BAD[k] = 1
            elif lhs == target:
                if npk < maxpts:
                    for j in range(n):
                        PTS[k, npk, j] = out[t, j]
                npk += 1
        NP[k] = npk
        if npk == n + 1:
            for i in range(n):
                for j in range(n):
                    M[i, j] = PTS[k, i + 1, j] - PTS[k, 0, j]
            DET[k] = lift(det_mod(M))
    return 0
