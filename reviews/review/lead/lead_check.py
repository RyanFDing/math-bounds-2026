#!/usr/bin/env python3
"""Lead reviewer's own exact checks of chi(R^10) <= 28812 (written from SPEC.md/FORMATS.md; no producer code reused).
Usage (from repo root): python3 review/lead/lead_check.py
Checks: L1 Gram PD; L2 index; L3 Schur complement / layer lattice; L4 isometry W and the three M_l; L5 arithmetic of U, Lw, cutoff;
L6 short vectors of G10 by a DIFFERENT enumeration (dual-box bound + exact filter, not Fincke-Pohst);
L7 every certificate re-checked exactly, and coverage up to sign; L8 max vertex norm of the L9 vertex file recomputed exactly."""
import json, lzma, itertools, sys, time
from fractions import Fraction as F
from math import isqrt, lcm
import numpy as np

R = "prestige-geo/chrom/"
lat = json.load(open(R + "lattice_28812.json"))
G = [[F(x) for x in r] for r in lat["gram"]]
SUB = lat["sub"]; n = 10
W = json.load(open(R + "W_isometry.json"))["W"]
dc = json.load(open(R + "dcert/dcert_28812.json"))
cv = json.load(open(R + "covrad/outL9/lattice_L9.covrad.json"))
out = []
def rep(name, ok, det=""):
    out.append((name, ok, det)); print(("PASS " if ok else "FAIL ") + name + " | " + det, flush=True)

def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(r) for r in zip(*A)]
def det(A):
    A = [[F(x) for x in r] for r in A]; m = len(A); d = F(1)
    for k in range(m):
        p = next((i for i in range(k, m) if A[i][k] != 0), None)
        if p is None: return F(0)
        if p != k: A[k], A[p] = A[p], A[k]; d = -d
        d *= A[k][k]
        for i in range(k + 1, m):
            f = A[i][k] / A[k][k]
            for j in range(k, m): A[i][j] -= f * A[k][j]
    return d
def inv(A):
    m = len(A); M = [[F(x) for x in r] + [F(int(i == j)) for j in range(m)] for i, r in enumerate(A)]
    for k in range(m):
        p = next(i for i in range(k, m) if M[i][k] != 0); M[k], M[p] = M[p], M[k]
        pv = M[k][k]; M[k] = [x / pv for x in M[k]]
        for i in range(m):
            if i != k and M[i][k] != 0:
                f = M[i][k]; M[i] = [a - f * b for a, b in zip(M[i], M[k])]
    return [r[m:] for r in M]
def ip(a, b, Gm=G): return sum(a[i] * Gm[i][j] * b[j] for i in range(len(a)) for j in range(len(b)) if a[i] and b[j])

# L1 symmetric + PD via leading principal minors (Sylvester)
sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
minors = [det([r[:k] for r in G[:k]]) for k in range(1, n + 1)]
rep("L1 G symmetric, positive definite (Sylvester minors)", sym and all(m > 0 for m in minors), f"min leading minor {float(min(minors)):.6g}, det G = {minors[-1]}")
# L2 index
d = det(SUB); rep("L2 |det sub| = 28812", abs(d) == 28812 and lat["index"] == 28812, f"det = {d}")
# L3 Schur complement
A = [r[:8] for r in G[:8]]; Bm = [r[8:] for r in G[:8]]; C = [r[8:] for r in G[8:]]
Sc = [[C[i][j] - sum(Bm[k][i] * x for k, x in enumerate([sum(inv(A)[k][l] * Bm[l][j] for l in range(8)) for k in range(8)])) for j in range(2)] for i in range(2)]
s2 = Sc[0][0]; e = 2 * Sc[0][1] / s2
rep("L3 Schur complement = s2*[[1,e/2],[e/2,1]], s2=361/400, e=+-1", Sc[1][1] == s2 and Sc[1][0] == Sc[0][1] and s2 == F(361, 400) and e in (1, -1), f"Schur={Sc}, e={e}")
# minimal vectors of the layer lattice: with e=-1 they are pi(b9), pi(b10), pi(b9+b10); check that these three have norm s2 and that s2 is the min
lay = lambda a, b: a * a * s2 + 2 * a * b * Sc[0][1] + b * b * s2
mins = sorted({(lay(a, b), (a, b)) for a in range(-3, 4) for b in range(-3, 4) if (a, b) != (0, 0)})[:6]
third = (1, 1) if e == -1 else (1, -1)
rep("L3b the three edge directions are b9, b10, b9+b10 (e=-1); their layer norms = s2 = layer minimum", all(m[0] == s2 for m in mins) and lay(*third) == s2 and sorted(m[1] for m in mins) == sorted([(1, 0), (-1, 0), (0, 1), (0, -1), third, (-third[0], -third[1])]), f"6 minimal layer vectors {[m[1] for m in mins]}")
# L4 W
WtGW = mm(T(W), mm(G, W)); dW = det(W)
img = lambda c: [sum(W[i][j] * c[j] for j in range(n)) for i in range(n)]
e9 = [0] * 8 + [1, 0]; e10 = [0] * 9 + [1]
Kblock_ok = all(W[i][j] == 0 for i in range(8, 10) for j in range(8)) and abs(det([r[:8] for r in W[:8]])) == 1
okW = WtGW == G and abs(dW) == 1 and all(isinstance(x, int) for r in W for x in r)
rep("L4 W integer, det +-1, W^T G W = G", okW, f"det W = {dW}")
rep("L4b W(K)=K (columns 1-8 stay in K, K-block unimodular); W b9 = b10; W b10 = -b9-b10 (= w^2 b9 up to K)", Kblock_ok and img(e9) == e10 and img(e10)[8:] == [-1, -1], f"W b10 = {img(e10)}")
# hence W(M_b9) = K + Z b10 = M_b10 and W(M_b10) = K + Z(W b10); W b10 = k - b9 - b10 with k in K -> M_{b9+b10}. Check k:
rep("L4c W b10 has zero K-part or K-part in K (integer) -> W(M_b10) = M_{b9+b10}", all(isinstance(x, int) for x in img(e10)), f"K-part {img(e10)[:8]}")
# L9 Gram equals leading 9x9 block
G9 = [[F(x) for x in r] for r in (json.loads(cv["gram"].replace("'", '"')) if isinstance(cv["gram"], str) else cv["gram"])]
rep("L4d covrad Gram == leading 9x9 block of G", G9 == [r[:9] for r in G[:9]], "")
# L5 arithmetic
R2 = F(cv["R2_upper"]); U = 4 * (R2 + s2 / 12); Lw = F(dc["Lw"]); cut = F(dc["cutoff"])
m = cut - Lw - U
rep("L5 U = 4(R2 + s2/12) == dcert U; Lw > U; cutoff >= (sqrt Lw + sqrt U)^2", U == F(dc["U"]) and Lw > U and m >= 0 and m * m >= 4 * Lw * U,
    f"R2={R2}={float(R2):.10f} U={U}={float(U):.10f} Lw={Lw} margin Lw-U={float(Lw-U):.6g} cutoff={cut} ((sqrtLw+sqrtU)^2={float(Lw+U+2*(Lw*U)**0.5 if False else (float(Lw)**.5+float(U)**.5)**2):.6f})")
# L6 enumeration of G10 vectors with |v|^2 < cutoff. S = sub G sub^T (Gram of G10 basis). For x in Z^10: x_i^2 <= cut * (S^-1)_ii (dual bound).
S = mm(SUB, mm(G, T(SUB))); Si = inv(S)
bnd = [isqrt(int(cut * Si[i][i])) + 1 for i in range(n)]
print("dual-box bounds", bnd, "box size", np.prod([2 * b + 1 for b in bnd], dtype=float), flush=True)
den = 1
for r in S:
    for x in r: den = lcm(den, x.denominator)
Sint = np.array([[int(x * den) for x in r] for r in S], dtype=object)
Sf = np.array([[float(x) for x in r] for r in S]); cutden = int(cut * den)
t0 = time.time()
# vectorised box sweep: iterate over first 7 coords, vectorise last 3
ranges = [np.arange(-b, b + 1) for b in bnd]
tail = np.array(list(itertools.product(*ranges[7:])), dtype=np.int64)            # (m,3)
Stt = Sf[7:, 7:]; tailq = np.einsum("ki,ij,kj->k", tail, Stt, tail)
found = []
for head in itertools.product(*ranges[:7]):
    h = np.array(head, dtype=np.int64)
    hq = h @ Sf[:7, :7] @ h
    cross = 2 * (tail @ (Sf[7:, :7] @ h))
    q = hq + cross + tailq
    for k in np.nonzero(q < float(cut) + 1e-6)[0]:
        x = list(head) + [int(v) for v in tail[k]]
        if any(x):
            qq = sum(x[i] * Sint[i][j] * x[j] for i in range(n) for j in range(n))
            if qq < cutden: found.append(x)
print(f"enumeration {len(found)} vectors in {time.time()-t0:.0f}s", flush=True)
# convert to L10 coordinates v = x^T SUB
vs = [tuple(sum(x[i] * SUB[i][j] for i in range(n)) for j in range(n)) for x in found]
canon = lambda v: max(v, tuple(-a for a in v))
setv = {canon(v) for v in vs}
mn = min(ip(list(v), list(v)) for v in vs)
rep("L6 own enumeration (dual box, exact filter): #nonzero v in G10 with |v|^2 < 27", len(vs) == 330 and len(setv) == 165, f"{len(vs)} vectors, {len(setv)} up to sign, min |v|^2 = {mn} = {float(mn):.4f}")
# L7 certificates
certs = dc["certs"]; cset = {}
for c in certs: cset.setdefault(canon(tuple(c["v"])), 0); cset[canon(tuple(c["v"]))] += 1
SUBi = inv([[F(x) for x in r] for r in SUB])
inG10 = all(all((sum(F(c["v"][i]) * SUBi[i][j] for i in range(n))).denominator == 1 for j in range(n)) for c in certs)
rep("L7a certificate set == enumeration up to sign; no duplicates; every cert v lies in G10", set(cset) == setv and max(cset.values()) == 1 and inG10, f"{len(cset)} certs")
worst = None; bad = 0
for c in certs:
    v = [F(a) for a in c["v"]]; wv = [F(0)] * n; beta = F(0); okc = True
    for h, mu in c["mu"]:
        mu = F(mu); okc &= mu >= 0 and all(isinstance(a, int) for a in h)
        wv = [a + mu * b for a, b in zip(wv, h)]; beta += mu * ip(h, h) / 2
    t = ip(wv, [a / 2 for a in v]) - beta; ww = ip(wv, wv)
    okc &= t > 0 and ww > 0 and 4 * t * t >= Lw * ww
    r = 4 * t * t / ww if ww > 0 else None
    if not okc: bad += 1
    if worst is None or (r is not None and r < worst[0]): worst = (r, c["v"])
rep("L7b every certificate valid exactly (mu>=0, h integer, t>0, (2t)^2 >= Lw |w|^2)", bad == 0, f"min certified D^2 = {float(worst[0]):.9f} at v = {worst[1]}")
# L8 max vertex norm (exact) of the L9 vertex list; plus count
G9i_den = 1
for r in G9:
    for x in r: G9i_den = lcm(G9i_den, x.denominator)
G9i = np.array([[int(x * G9i_den) for x in r] for r in G9], dtype=object)
G9f = np.array([[float(x) for x in r] for r in G9])
Ds, Cs = [], []
for line in lzma.open(R + "covrad/outL9/lattice_L9.vertices.txt.xz", "rt"):
    a = line.split()
    if not a or a[0].startswith("#"): continue
    Ds.append(int(a[0])); Cs.append([int(x) for x in a[1:]])
Df = np.array(Ds, dtype=float); Cf = np.array(Cs, dtype=float)
nf = np.einsum("ki,ij,kj->k", Cf, G9f, Cf) / Df ** 2
top = np.nonzero(nf >= nf.max() * (1 - 1e-9))[0]
ex = [F(sum(Cs[k][i] * G9i[i][j] * Cs[k][j] for i in range(9) for j in range(9)), G9i_den * Ds[k] ** 2) for k in top]
mx = max(ex)
rep("L8 L9 vertex file: count and exact max |x|^2 == R2_upper", len(Ds) == 1031456 and mx == R2 and sum(1 for x in ex if x == mx) == 152, f"{len(Ds)} vertices, max = {mx}, attained {sum(1 for x in ex if x == mx)} times")
print("ALL PASS" if all(o[1] for o in out) else "SOME FAIL")
json.dump([dict(check=a, ok=b, detail=c) for a, b, c in out], open("review/lead/lead_check.json", "w"), indent=1)
