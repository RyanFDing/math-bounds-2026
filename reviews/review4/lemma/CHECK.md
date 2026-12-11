# review4 / subagent L: exact checks downstream of the K12 tiling

## RESULT (first)

**PASS.** Taking from the lead's tiling check: Rd2 = 8/3, Rs2 = 52/25 (largest non-deep r2, from the type headers), and
Claim 3 of Lemma B. Then exactly:

- Schur complement S = (73/20) [[1, -1/2], [-1/2, 1]] holds exactly. tau2 = 73/20. The short third edge is b13 + b14
  (|pi(b13 + b14)|^2 = 73/20). b13 - b14 gives 219/20 = 3 tau2, the long diagonal.
- c13 and c14, recomputed as G12^{-1} G[0..11][l], match lattice14.json exactly. c_l3 = c13 + c14.
- All 252 deep centres z satisfy G12 z in Z^12 exactly (z in K12*). They are pairwise distinct mod K12.
- **delta_l^2 = dist(c_l, K12*)^2 = 2351/3600 (= 0.653056) for all three edges b13, b14, b13+b14.** Each has a unique
  minimiser, and the next value is 2651/3600. This is exhaustive exact Fincke-Pohst, cross-checked in a second random
  unimodular basis.
- Exact closed form (LEMMA.md C.4): Bnd = Rd2 - delta^2/4 + tau2/4 = **49189/14400**. This is independent of Rs2 in
  the relevant range.
- **U0 = 4 (Bnd + tau2/12) = 4 Rd2 - delta^2 + 4 tau2/3 = 53569/3600 = 14.880278 <= U = 149/10 = 53640/3600.**
  **Margin 71/3600 = 0.019722.**
- U0 is also obtained with the SPEC14 method: rational delta0 = 404059/500000 <= delta, a uniform rational partition with
  K = 4096, and SPEC14's phi. This gives the exact upper bound U0 <= 14.880597 <= 149/10 (TRUE, exact comparison).
  K = 512 gives 14.882825 (passes). K = 64 gives 14.900395 > 14.9 and fails: the partition must be fine enough.
- Sensitivity (other inputs fixed):
  - Rd2 may rise to 38471/14400 = 2.671597, a headroom of 71/14400 = 0.00493.
  - delta^2 may fall to 19/30 = 0.63333.
  - Rs2 may rise to about 2.334924 (float root of a quadratic; bisection with exact evaluation agrees), a headroom of
    about 0.2549 over 52/25.
  - **U0 is the same, 53569/3600, for Rs2 = 56/27 and for Rs2 = 52/25.**
- Side info: dist(c_l, DH - DH)^2 is also 2351/3600, because DH - DH meets all 729 classes of K12*/K12. So the K12*
  relaxation in SPEC14 loses nothing.
- The cutoff for the separation certificate (not my task; checked only as arithmetic) passes:
  61 - 77/5 - 149/10 = 307/10 >= 0 and 4 (77/5)(149/10) = 22946/25 <= (307/10)^2 = 94249/100, so
  61 >= (sqrt Lw + sqrt U)^2. Lw = 77/5 > U.
- FLOAT ESTIMATE, not load-bearing: local maxima of dist(x, L14)^2 found by random-start ascent reach about
  **3.3058** at most (see the section below). This is far below U0/4 = 3.7201, so 4 R^2 is about 13.2, well under U0 = 14.88.
  Nothing suggests the bound is violated.

Defects in the lemmas: none that affects the bound. The ranked list of SPEC14 imprecisions is in LEMMA.md. The main
ones:
1. "Rs2 ... (claimed 56/27)" is wrong; Rs2 = 52/25. This is harmless.
2. SPEC14's phi is conservative in its outer branches. This is harmless and never active here.
3. g is "decreasing" in SPEC14 but only non-increasing. This is cosmetic.

## Exact numbers

| quantity | value |
|---|---|
| det G12 | 729; diag 4; G12 equals the k12_holes.json gram: true |
| S | [[73/20, -73/40], [-73/40, 73/20]] |
| vertical norm G[l][l] - c_l^T G12 c_l | 73/20 for b13, b14, b13+b14 |
| det G14 / (det G12 det S) | 1 (det G14 = 11654523/1600) |
| \|det sub\| | 3720087 |
| c_l3 = c13 + c14 | (-1/15, 29/40, -139/120, -29/40, 1/20, -11/120, 27/40, -151/120, -3/40, -2/3, -1/15, 77/120) |
| denominators of G12^{-1} | {1, 3} |
| hole types (headers) | deep 8/3 (den 3, 252 centres), shallow 2 (den 3, 224), simplex 56/27 (den 9, file), simplex 52/25 (den 15, file) |
| Rd2, Rs2 | 8/3, 52/25 |
| deep centres with G12 z not integral | 0 of 252 |
| dist(c_l, K12*)^2, l = b13 / b14 / b13+b14 | 2351/3600 each; minimiser m (K12* point G12^{-1} m): (-1,1,-1,0,0,0,1,0,1,0,0,0) / (0,-1,1,-1,0,-1,1,-1,0,0,-1,-1) / (-1,0,0,-1,0,-1,2,-1,1,0,-1,-1) |
| second-smallest distance^2 | 2651/3600 (all three) |
| r_s^2 = Rd2 - Rs2 | 44/75 (>= delta^2/4 = 2351/14400) |
| Bnd (middle value) | 49189/14400 = 3.415903 |
| off-middle bound phi(Rd2, Rs2) | 4348561/1314000 = 3.309407 (Rs2 = 52/25); 14078761/4257360 = 3.306923 (Rs2 = 56/27) |
| U0 | 53569/3600 = 14.8802778 |
| U - U0 | 71/3600 |
| Lw - U0 | 1871/3600 = 0.5197 |

### Proof that the minimum distance is found (step 4)

For each l, t = G12 c_l is the l-th column of G restricted to rows 0..11. Then
dist(c_l, K12*)^2 = min_{m in Z^12} (m - t)^T Q (m - t) with Q = G12^{-1}.

Write the exact factorisation Q = L D L^T (Fractions, D > 0). Then (m - t)^T Q (m - t) = sum_j D_j (y_j + s_j)^2, where
y = m - t and s_j = sum_{i>j} L_ij y_i depends only on the coordinates above j.

The enumeration fixes m_11, then m_10, and so on down to m_0. At level j it takes every integer m_j with
D_j (m_j - t_j + s_j)^2 <= (remaining budget). The integers are found by walking outward from ceil(t_j - s_j) in both
directions until the exact test fails. This is exhaustive because (m - centre)^2 is monotone on each side of the centre.

The radius is R^2 = the value at m0 = round(t). m0 is a candidate, so the minimum is <= R^2. Every m with value <= R^2 is
enumerated: 1361, 183 and 610 points for the three edges. The minimum is taken exactly.

Cross-check: crosscheck_dual.py applies a random unimodular change of basis (a different tree), uses radius 1, and
reaches the same minimum 2351/3600 with one minimiser each. It finds 57 points of value <= 1. Sanity check: the
enumerator finds exactly 756 nonzero vectors of K12* with norm <= 4/3, all of norm 4/3, as expected for K12* (which is
isometric to K12/sqrt 3). The minimiser was also re-evaluated in K12 coordinates: (c - x)^T G12 (c - x) with
x = G12^{-1} m equals the same value (assert).

### Side check (not the tiling certificate)

side_holes.py computes the exact dist(z, K12)^2 for all 252 deep and 224 shallow centres. It equals the listed r2 for
every centre. Every deep centre has 81 nearest lattice points and every shallow centre has 18, matching SPEC14's
description. This does not replace the lead's check of (i)-(iv) and the volume identity.

## Float estimate of R(L14)^2 (ESTIMATE ONLY, not load-bearing)

covrad_estimate.py works as follows:
- Exact LLL on the Gram matrix, then floating-point Cholesky and QR.
- An exhaustive float Fincke-Pohst gives the closest vector and the near points.
- Random starts, uniform in a fundamental parallelepiped.
- Eps-active-set ascent: step along minus the min-norm point of conv{p - x : p eps-nearest}, line search, step <= 0.1,
  and the neighbour set is recomputed after each 0.1 of movement.
- The final dist^2 is recomputed by exhaustive enumeration. On convergence 15-18 lattice points are equidistant, i.e. a
  Voronoi vertex.

covrad_structured.py starts from the configuration that is extremal for the Lemma C/D bound: the K-part is
d1 + (c13 - x*)/2 and the layer part is the triangle centroid. Results:
- Start values are 2.72-2.84 (where the bound allows 3.72).
- After ascent the values are 3.27-3.31.
- The maximum is 3.3058 (30 starts).

Random run: 600 starts, seed 20261211, 2552 s on 1 core. The 1500-start run was aborted at about 50 starts because
it was too slow under load; its numbers are consistent with the 600-start run.
- **Maximum found: 3.30529.** Top values are 3.3053, 3.3048, 3.3037, 3.3037, 3.3027, and so on.
- All local maxima lie in [2.9998, 3.3053], and about 90% are above 3.19.
- Overall maximum including the structured run: **3.3058**, so 4 R^2 >= about 13.22 (float).

Conclusion of the estimate: R(L14)^2 is plausibly about 3.31, so 4 R^2 is about 13.2. The proved U0 = 14.88 is valid and
about 12% above it, and nothing here contradicts the bound. A float local search can only give lower estimates of R^2,
not the true value.

## Commands run (all from my own scripts; Python 3.13, Fractions; numpy only for the float estimate)

```
git branch --show-current; ls / wc -c r12/records/chi14/*
cat r12/records/chi14/{SPEC14.md,README.md,claim14.json,lattice14.json}; cat prestige-geo/chrom/{SPEC.md,FORMATS.md}
python3 -c '... print k12_holes.json type headers (no centre files opened) ...'
python3 review4/lemma/exact_inputs.py r12/records/chi14 $SCRATCH/exact_inputs.json        # steps 2, 3, 4 (1.3 s)
python3 review4/lemma/crosscheck_dual.py                                                    # step 4 cross-check (27 s)
python3 review4/lemma/bound.py $SCRATCH/bound.json                                          # step 5 (0.7 s)
python3 review4/lemma/side_holes.py                                                         # side check (11 s)
python3 review4/lemma/dh_diff.py                                                            # dist(c_l, DH-DH)
OMP_NUM_THREADS=1 python3 review4/lemma/covrad_estimate.py 1500 20261211 $SCRATCH/cov_1500.json   # step 6 (1 core)
OMP_NUM_THREADS=1 python3 review4/lemma/covrad_structured.py 30 $SCRATCH/cov_struct.json         # step 6 structured
python3 -c '... exact cutoff arithmetic ...'
```
$SCRATCH = /tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/lemma. Copies of the
exact outputs are in review4/lemma/out/.

## Deviations, things skipped, and notes

- **python-flint and gmpy2 are NOT installed** in this container, contrary to the brief, and scipy is absent. All exact
  work uses Python `fractions.Fraction` and int. I installed nothing.
- Step 5 asked for a rational delta0 and a rational partition. I did that (bound.py, part II). The primary value of U0
  is the exact closed form (LEMMA.md C.4), which needs no square root: only delta^2 enters. Both pass.
- I opened only the allowed files. From k12_holes.json I used the gram, the type headers and the deep/shallow centre
  lists, and I did not open the simplex centre files. I did not open r12/*.py, r12/out*, r12/covrad/, r12/verify14/,
  r12/REPORT.md, r12/SPEC_LAYER.md, prestige-geo/**/*.py, or dcert14.json.
- Extra checks beyond the brief: the side check of the deep/shallow radii and vertex counts, dist(c_l, DH - DH), and
  the cutoff arithmetic. The Delaunay certificate (i)-(iv) and the separation certificate were NOT checked by me; they
  are inputs.
- One short computation (side_holes/dh_diff/structured, each < 2 min) briefly ran alongside the 1-core background
  estimate.
- I did not commit, push or send anything.
