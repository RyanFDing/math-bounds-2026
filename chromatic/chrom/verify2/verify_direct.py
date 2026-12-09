#!/usr/bin/env python3
"""Direct n-dim route verifier. usage: verify_direct.py lattice.json covrad.json vertices(.xz|plain) dcert.json
   Use '-' for dcert (skips C,D) or for lattice 'sub' absent (skips A2).  Exact arithmetic throughout."""
import os, sys, json, ast, lzma, time, math
from fractions import Fraction as F
from math import gcd
import numpy as np

RES = []; T0 = time.time()
def rec(name, ok, detail=''):
    RES.append((name, bool(ok), detail)); print(('PASS ' if ok else 'FAIL ') + name + ' | ' + detail, flush=True)
def mat(x): return ast.literal_eval(x) if isinstance(x, str) else x
def fm(x): return [[F(e) for e in r] for r in mat(x)]
def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]
def det_frac(A):
    n = len(A); A = [r[:] for r in A]; d = F(1)
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None: return F(0)
        if p != k: A[k], A[p] = A[p], A[k]; d = -d
        d *= A[k][k]
        for i in range(k+1, n):
            f = A[i][k]/A[k][k]
            for j in range(k, n): A[i][j] -= f*A[k][j]
    return d
def pivots(G):
    n = len(G); A = [r[:] for r in G]; out = []
    for k in range(n):
        p = A[k][k]; out.append(p)
        if p <= 0: return out, False
        for i in range(k+1, n):
            f = A[i][k]/p
            for j in range(k, n): A[i][j] -= f*A[k][j]
    return out, True
def rank_exact(rows, n):
    M = [[F(x) for x in r] for r in rows]; rk = 0
    for c in range(n):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(rk+1, len(M)):
            if M[i][c] != 0:
                f = M[i][c]/M[rk][c]; M[i] = [a-f*b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk

def main(latp, covp, vertp, dcp):
    lat = json.load(open(latp)); cov = json.load(open(covp))
    G = fm(lat['gram']); n = len(G)
    # ---- A
    sym = all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
    piv, pd = pivots(G)
    rec('A1 G symmetric positive definite', sym and pd, f'n={n}, symmetric={sym}, pivots>0={pd}')
    dc = json.load(open(dcp)) if dcp != '-' else None
    S = [[int(x) for x in r] for r in mat(lat['sub'])] if 'sub' in lat else None
    if S is not None:
        dS = abs(det_frac([[F(x) for x in r] for r in S]))
        exp = [int(x['index']) for x in (lat, dc) if x is not None and 'index' in x]
        rec('A2 |det sub| = index (lattice file and dcert)', all(dS == e for e in exp) and bool(exp), f'|det sub|={dS}, indices given={exp}')
    else:
        rec('A2 skipped (no sub in lattice file)', True, '')
    Gc = fm(cov['gram'])
    rec('A3 covrad gram == lattice gram, n equal', Gc == G and cov.get('n', n) == n, f'covrad n={cov.get("n")}')
    # ---- B (streaming)
    t = time.time()
    Hs = np.array(cov['facet_vectors'], dtype=np.int64); nf = Hs.shape[0]
    assert Hs.shape == (nf, n) and 'symmetry' not in cov
    den = 1
    for r in G:
        for x in r: den = den*x.denominator//gcd(den, x.denominator)
    Gi = np.array([[int(x*den) for x in r] for r in G], dtype=np.int64)
    Ah = Hs @ Gi; hh = np.einsum('ij,ij->i', Ah, Hs)
    R2 = F(cov['R2_upper']); R2f = float(R2)
    hmax = float(np.linalg.norm(Hs.astype(float), axis=1).max()); had = hmax**n
    use_float_det = had*n*n*2.3e-16 < 0.25
    Hf = Hs.astype(np.float64)
    rng = np.random.default_rng(1)
    maxAh = int(np.abs(Ah).max()); maxhh = int(hh.max()); maxG = int(np.abs(Gi).max())
    nv = 0; viol = 0; rank_ok = 0; fallback = 0; tmin = 10**9; tmax = 0; nonsimple = 0
    best = None; best_cnt = 0; over_R2 = 0; obj_chunks = 0; maxD = 0; maxC = 0
    CH = max(500, int(2e7//max(nf, 1)))
    vf = open(vertp, 'rb') if not vertp.endswith('.xz') else lzma.open(vertp, 'rb')
    def process(block):
        nonlocal nv, viol, rank_ok, fallback, tmin, tmax, nonsimple, best, best_cnt, over_R2, obj_chunks, maxD, maxC
        raw = b''.join(l for l in block if l.strip() and not l.lstrip().startswith(b'#'))
        if not raw: return
        try:
            arr = np.fromstring(raw, dtype=np.float64, sep=' ')
            assert np.abs(arr).max() < 2**52
            V = arr.reshape(-1, n+1).astype(np.int64)
        except (ValueError, AssertionError):
            rows = [[int(x) for x in l.split()] for l in raw.splitlines() if l.strip()]
            assert all(len(r) == n+1 for r in rows)
            V = np.array(rows, dtype=object)
        for s in range(0, V.shape[0], CH):
            Vb = V[s:s+CH]; D = Vb[:, 0]; C = Vb[:, 1:]
            assert min(D) > 0
            cD = int(max(D)); cC = int(np.abs(C).max()); maxD = max(maxD, cD); maxC = max(maxC, cC)
            safe = (cD*maxhh + 2*n*cC*maxAh < 2**62) and (n*cC*maxG < 2**62) and Vb.dtype != object
            if not safe:
                obj_chunks += 1; D = D.astype(object); C = C.astype(object)
                Ahh = Ah.astype(object); Gio = Gi.astype(object); hho = hh.astype(object)
                slack = D[:, None]*hho[None, :] - 2*(C.dot(Ahh.T)); CG = C.dot(Gio)
                tight = np.array(slack == 0, dtype=bool); bad = int(np.array(slack < 0, dtype=bool).any(axis=1).sum())
                cf = CG.astype(np.float64); Cf = C.astype(np.float64); Df = D.astype(np.float64)
            else:
                slack = D[:, None]*hh[None, :] - 2*(C @ Ah.T); tight = slack == 0
                bad = int((slack < 0).any(axis=1).sum()); CG = C @ Gi
                cf = CG.astype(np.float64); Cf = C.astype(np.float64); Df = D.astype(np.float64)
            viol += bad; m = D.shape[0]; nv += m
            nt = tight.sum(axis=1); tmin = min(tmin, int(nt.min())); tmax = max(tmax, int(nt.max())); nonsimple += int((nt > n).sum())
            # rank n
            cert = np.zeros(m, dtype=bool)
            if use_float_det:
                for k in np.unique(nt):
                    if k < n: continue
                    sel = np.where(nt == k)[0]
                    for trial in range(30):
                        todo = sel[~cert[sel]]
                        if todo.size == 0: break
                        ti = np.argsort(~tight[todo], axis=1, kind='stable')[:, :k]
                        if not (trial == 0 and k == n):
                            ti = np.take_along_axis(ti, np.argsort(rng.random(ti.shape), axis=1)[:, :n], axis=1)
                        ti = ti[:, :n]
                        cert[todo[np.abs(np.linalg.det(Hf[ti])) > 0.5]] = True
            for i in np.where(~cert)[0]:
                if nt[i] < n: continue
                fallback += 1
                if rank_exact(Hs[tight[i]].tolist(), n) == n: cert[i] = True
            rank_ok += int(cert.sum())
            # norms
            ratio = np.einsum('ij,ij->i', cf, Cf)/(float(den)*Df*Df)
            thr = min(float(ratio.max()), R2f)*(1-1e-9)
            for i in np.where(ratio > thr)[0]:
                q = F(sum(int(CG[i, k])*int(C[i, k]) for k in range(n)), den*int(D[i])**2)
                if q > R2: over_R2 += 1
                if best is None or q > best: best, best_cnt = q, 1
                elif q == best: best_cnt += 1
    while True:
        block = vf.readlines(24_000_000)
        if not block: break
        process(block)
    rec('B1 vertex file streamed', nv > 0, f'{nv} vertices, {nf} facets, chunk={CH}, object-int chunks (overflow fallback)={obj_chunks}, max D={maxD}, max|c|={maxC}, {time.time()-t:.1f}s')
    rec('B2 every vertex satisfies every inequality (exact)', viol == 0, f'violating vertices={viol}')
    rec(f'B4 tight rank = {n} at every vertex', rank_ok == nv, f'{rank_ok}/{nv}; exact fallback on {fallback}; float-det method {"on" if use_float_det else "off (Hadamard bound too large)"} (Hadamard {had:.3e}); tight min/max={tmin}/{tmax}; non-simple={nonsimple}')
    rec('B5 max c^T G c over vertices <= R2_upper', best is not None and best <= R2 and over_R2 == 0, f'max={best} ({float(best):.9f}) R2_upper={R2}; equal={best == R2}; #vertices attaining max={best_cnt}')
    # ---- C, D
    if dc is None:
        return
    U = 4*R2; Ud = F(dc['U']); Lw = F(dc['Lw']); cutoff = F(dc['cutoff'])
    rec('C0 dcert gram/sub equal lattice file', fm(dc['gram']) == G and (S is None or [[int(x) for x in r] for r in mat(dc['sub'])] == S), '')
    rec('C1 U = 4*R2_upper; dcert U >= U', Ud >= U, f'U={U} ({float(U):.6f}); dcert U={Ud}')
    rec('C2 Lw > dcert U', Lw > Ud, f'Lw={Lw} ({float(Lw)}), U={float(Ud):.6f}')
    mrg = cutoff - Lw - Ud
    rec('C3 cutoff >= (sqrt Lw + sqrt U)^2 (exact)', mrg >= 0 and mrg*mrg >= 4*Lw*Ud, f'cutoff={cutoff}; (sqrtLw+sqrtU)^2={(math.sqrt(Lw)+math.sqrt(Ud))**2:.6f}')
    if S is None: return
    Sf = [[F(x) for x in r] for r in S]; H = mm(mm(Sf, G), tr(Sf))
    d = [F(0)]*n; qm = [[F(0)]*n for _ in range(n)]; A = [r[:] for r in H]
    for i in range(n):
        d[i] = A[i][i]
        for j in range(i+1, n): qm[i][j] = A[i][j]/d[i]
        for j in range(i+1, n):
            for k in range(j, n):
                A[j][k] -= qm[i][j]*A[i][k]
                if k != j: A[k][j] = A[j][k]
    found = []; x = [0]*n
    def ints(c, T):
        if T < 0: return []
        r = math.sqrt(float(T)); lo = math.floor(float(c)-r)-2; hi = math.ceil(float(c)+r)+2
        return [y for y in range(lo, hi+1) if (y-c)**2 <= T]
    def en(i, rem):
        if i < 0: found.append(tuple(x)); return
        c = -sum(qm[i][j]*x[j] for j in range(i+1, n))
        for y in ints(c, rem/d[i]):
            x[i] = y; en(i-1, rem - d[i]*(y-c)**2)
        x[i] = 0
    tD = time.time(); en(n-1, cutoff)
    vecs = {}
    for xs in found:
        if not any(xs): continue
        v = tuple(int(sum(xs[i]*S[i][j] for i in range(n))) for j in range(n))
        nr = sum(xs[i]*sum(H[i][j]*xs[j] for j in range(n)) for i in range(n))
        if nr < cutoff:
            f0 = next(a for a in v if a != 0); vecs[v if f0 > 0 else tuple(-a for a in v)] = nr
    rec('D0 exact enumeration of G-lattice vectors below cutoff', len(vecs) > 0, f'{2*len(vecs)} nonzero vectors ({len(vecs)} up to sign), min |v|^2={min(vecs.values())} ({float(min(vecs.values())):.4f}), {time.time()-tD:.1f}s')
    certs = {}; dup = 0
    for c in dc['certs']:
        v = tuple(int(a) for a in c['v']); f0 = next(a for a in v if a != 0); k = v if f0 > 0 else tuple(-a for a in v)
        dup += k in certs; certs[k] = c
    missing = [k for k in vecs if k not in certs]; extra = [k for k in certs if k not in vecs]
    rec('D1 every v has an entry', not missing, f'missing={len(missing)}, extra={len(extra)}, duplicates={dup}')
    gip = lambda a, b: sum(a[i]*sum(G[i][j]*b[j] for j in range(n)) for i in range(n))
    fails = []; mr = None; mk = None
    for key in vecs:
        c = certs.get(key)
        if c is None: continue
        v = [int(a) for a in c['v']]; w = [F(0)]*n; beta = F(0); ok = True
        for h, mu in c['mu']:
            mu = F(mu)
            if mu < 0 or len(h) != n or not all(type(a) is int for a in h): ok = False; break
            for i in range(n): w[i] += mu*h[i]
            beta += mu*gip(h, h)/2
        if not ok: fails.append((key, 'bad mu/h')); continue
        tt = gip(w, v)/2 - beta; ww = gip(w, w)
        if not (tt > 0 and ww > 0 and (2*tt)**2 >= Lw*ww): fails.append((key, 'inequality')); continue
        r = (2*tt)**2/ww
        if mr is None or r < mr: mr, mk = r, key
    rec('D2 all certificates valid', not fails and not missing, f'{len(vecs)-len(fails)-len(missing)}/{len(vecs)} valid; failures={fails[:3]}; min (2t)^2/(w^T G w)={float(mr) if mr else None} (Lw={float(Lw)})')

if __name__ == '__main__':
    a = sys.argv[1:]
    assert len(a) == 4, __doc__
    main(*a)
    print('RESULT:', 'ALL PASS' if all(r[1] for r in RES) else 'FAILURES: ' + '; '.join(r[0] for r in RES if not r[1]), f'({time.time()-T0:.1f}s)')
