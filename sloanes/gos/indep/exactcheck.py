#!/usr/bin/env python3
"""Independent exact checker for Game of Sloanes packings.

Every decimal string in a file is read as an exact rational number. All vectors
are scaled by one common denominator to Gaussian integers (scaling does not change
coherence). For each pair the squared normalised overlap
    r_ij = |<u_i,u_j>|^2 / (|u_i|^2 |u_j|^2)
is an exact rational; the maximum is found with exact integer cross-multiplication.
coherence = sqrt(max r) is then bracketed by integer square roots (floor/ceil) at
10^-P resolution, so the printed bounds are rigorous. Rank is computed exactly
(fraction-free elimination of the realified 2d x 2d Gram matrix sum u u^*).
"""
import sys, os, hashlib, json
from fractions import Fraction
from math import isqrt, lcm

P = 30  # digits for rigorous bracketing of the coherence

def read_vectors(path, d, n):
    toks = open(path).read().split()
    if len(toks) != 2 * d * n:
        raise ValueError(f"{path}: {len(toks)} numbers, expected {2*d*n}")
    fr = [Fraction(t) for t in toks]
    D = 1
    for f in fr:
        D = lcm(D, f.denominator)
    ints = [int(f * D) for f in fr]
    assert all(Fraction(ints[k], D) == fr[k] for k in range(len(fr)))
    re, im = ints[: d * n], ints[d * n:]
    vecs = [[(re[i * d + k], im[i * d + k]) for k in range(d)] for i in range(n)]
    return vecs

def inner(u, v):
    # <u,v> = sum conj(u_k) v_k  (Gaussian integers)
    a = b = 0
    for (ur, ui), (vr, vi) in zip(u, v):
        a += ur * vr + ui * vi
        b += ur * vi - ui * vr
    return a, b

def exact_rank_full(vecs, d):
    """Return True iff the vectors span C^d, i.e. det(sum u u^*) != 0.
    Uses the realification [[B,-C],[C,B]] (det = |det(B+iC)|^2) and
    exact Fraction Gaussian elimination."""
    G = [[(0, 0)] * d for _ in range(d)]
    for u in vecs:
        for r in range(d):
            for c in range(d):
                ar, ai = u[r]; br, bi = u[c]
                # u_r * conj(u_c)
                gr, gi = G[r][c]
                G[r][c] = (gr + ar * br + ai * bi, gi + ai * br - ar * bi)
    m = 2 * d
    A = [[Fraction(0)] * m for _ in range(m)]
    for r in range(d):
        for c in range(d):
            B, C = G[r][c]
            A[r][c] = Fraction(B); A[r][c + d] = Fraction(-C)
            A[r + d][c] = Fraction(C); A[r + d][c + d] = Fraction(B)
    rank = 0
    for col in range(m):
        piv = next((r for r in range(rank, m) if A[r][col] != 0), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        for r in range(rank + 1, m):
            if A[r][col] != 0:
                f = A[r][col] / A[rank][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[rank])]
        rank += 1
    return rank == m, rank // 2 if rank % 2 == 0 else rank / 2

def sqrt_bracket(num, den, p=P):
    """floor and ceil of sqrt(num/den)*10^p, exact integers."""
    s = num * 10 ** (2 * p)
    lo = isqrt(s // den)          # floor(sqrt(floor(s/den))) == floor(sqrt(s/den))
    hi = lo if lo * lo * den == s else lo + 1
    return lo, hi

def coherence(vecs):
    n = len(vecs)
    norms = [inner(u, u)[0] for u in vecs]
    if any(x == 0 for x in norms):
        raise ValueError("zero vector")
    best = (0, 1, None)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = inner(vecs[i], vecs[j])
            num = a * a + b * b
            den = norms[i] * norms[j]
            if num * best[1] > best[0] * den:
                best = (num, den, (i, j))
    return best

def certified_improvement(r1, r2, margin=Fraction(1, 10 ** 8)):
    """Exact test of sqrt(r1) + margin < sqrt(r2) for rationals r1,r2 >= 0.
    <=> sqrt(r2) > margin and r1 < r2 - 2 margin sqrt(r2) + margin^2
    <=> R := r2 + margin^2 - r1 > 0 and 4 margin^2 r2 < R^2 (and r2 > margin^2)."""
    if r2 <= margin * margin:
        return False
    R = r2 + margin * margin - r1
    return R > 0 and 4 * margin * margin * r2 < R * R

def fmt(lo, p=P):
    s = str(lo).rjust(p + 1, "0")
    return s[:-p] + "." + s[-p:]

def analyse(path, d, n, rank=True):
    vecs = read_vectors(path, d, n)
    num, den, pair = coherence(vecs)
    from math import gcd
    g = gcd(num, den); num //= g; den //= g
    lo, hi = sqrt_bracket(num, den)
    out = dict(path=path, sha256=hashlib.sha256(open(path, "rb").read()).hexdigest()[:16],
               d=d, n=n, coh2=Fraction(num, den), lo=lo, hi=hi, pair=pair,
               coh_str=fmt(lo), err=f"[{fmt(lo)}, {fmt(hi)}]")
    if rank:
        full, rk = exact_rank_full(vecs, d)
        out["full_rank"] = full
        out["rank"] = rk
        out["no_parallel"] = Fraction(num, den) < 1  # max |cos|^2 < 1 exactly
    return out

if __name__ == "__main__":
    import glob, re
    recdir, sotadir, outjson = sys.argv[1], sys.argv[2], sys.argv[3]
    results = []
    sota_cache = {}
    for f in sorted(glob.glob(os.path.join(recdir, "*.txt"))):
        m = re.match(r"(\d+)x(\d+)_", os.path.basename(f))
        d, n = int(m.group(1)), int(m.group(2))
        ours = analyse(f, d, n)
        sp = os.path.join(sotadir, f"{d}x{n}_sota.txt")
        if os.path.exists(sp):
            if sp not in sota_cache:
                sota_cache[sp] = analyse(sp, d, n, rank=False)
            s = sota_cache[sp]
            cert = certified_improvement(ours["coh2"], s["coh2"])
        else:
            s, cert = None, None
        row = dict(cell=f"{d}x{n}", ours=ours, sota=s, certified=cert)
        results.append(row)
        so = s["coh_str"][:16] if s else "no SOTA file"
        print(f"{d}x{n:<3} {os.path.basename(f):32s} ours={ours['coh_str'][:16]} sota={so:16s} "
              f"cert={cert} rank={ours['rank']} fullrank={ours['full_rank']} nopar={ours['no_parallel']}",
              flush=True)
    def enc(o):
        if isinstance(o, Fraction): return f"{o.numerator}/{o.denominator}"
        raise TypeError
    json.dump(results, open(outjson, "w"), default=enc, indent=1)
