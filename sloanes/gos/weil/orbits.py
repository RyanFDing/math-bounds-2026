"""All orbits of eigenvector lines (1-dim eigenspaces of every element) of PSL(2,p) Weil reps; coherence of each orbit
and of unions of up to 3 orbits (total <= 60); compare with SOTA of cell (d, size) and of smaller cells (deletion)."""
import numpy as np, sys, json, itertools
sys.path.insert(0, '..'); sys.path.insert(0, '.')
from symweil import weil, pclosure
from search import coh
S = json.load(open('../sota2/sota_all.json'))
for p, part in [(5,'even'),(7,'odd'),(7,'even'),(11,'even'),(13,'odd'),(11,'odd'),(13,'even')]:
    G = pclosure(list(weil(p, part)), 4000); Gs = np.array(G); d = G[0].shape[0]
    orbs = []; seenv = []
    for h in G:
        w, V = np.linalg.eig(h)
        for i in range(d):
            if np.sum(np.abs(w - w[i]) < 1e-6) != 1: continue
            v = V[:, i]/np.linalg.norm(V[:, i])
            if any(np.max(np.abs(O.conj().T @ v)) > 1-1e-7 for O in orbs): continue
            O = np.einsum('gab,b->ag', Gs, v)
            A = np.abs(O.conj().T @ O) > 1-1e-7; keep = []; taken = np.zeros(O.shape[1], bool)
            for j in range(O.shape[1]):
                if not taken[j]: keep.append(j); taken |= A[j]
            if len(keep) <= 60: orbs.append(O[:, keep])
    print(f"p={p} {part} d={d}: {len(orbs)} small orbits, sizes {sorted(o.shape[1] for o in orbs)}", flush=True)
    res = []
    for r in (1, 2, 3):
        for c in itertools.combinations(range(len(orbs)), r):
            U = np.concatenate([orbs[i] for i in c], axis=1); n = U.shape[1]
            if n > 60 or n < d+2: continue
            mu = coh(U)
            if mu > 0.999: continue
            for m in range(max(d+2, n-6), n+1):
                k = f"{d}x{m}"
                if k in S and S[k]['sota'] and mu < S[k]['sota'] - 1e-9: res.append((k, mu, S[k]['sota'], [orbs[i].shape[1] for i in c]))
            res.append((f"{d}x{n}(info)", mu, S.get(f"{d}x{n}", {}).get('sota'), [orbs[i].shape[1] for i in c]))
    for x in sorted(res, key=lambda t: (t[0], t[1]))[:400]:
        if '(info)' not in x[0]: print("  BEAT?", x)
    best = {}
    for x in res:
        if '(info)' in x[0] and (x[0] not in best or x[1] < best[x[0]][1]): best[x[0]] = x
    for k in sorted(best, key=lambda s: int(s.split('x')[1].split('(')[0])): print("  ", best[k])
