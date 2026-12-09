# Independent check of chi(R^10) <= 28812: computational core (L9 covering radius, L10 deep holes, separation)

Independent checker, branch cloud-review, written 2026-12-08 (UTC ~01:00). All code here is my own and written from the
mathematics. I did not import, run or read any producer script. Producer files were read only as data: the Gram matrix and
`sub` from `lattice_28812.json`, the Gram matrix from `lattice_L9.json`, `facet_vectors`, `vertex_max`, `R2_upper` from
`covrad/outL9/lattice_L9.covrad.json`, and the vertex file `lattice_L9.vertices.txt.xz`. Nothing under prestige-geo/ was modified.
I made no commits or pushes and sent nothing outward.

**Verdict: nothing contradicts the claim.** Every quantity I checked agrees exactly with the claimed values:
R(L9)^2 = 32730481/20793600 is confirmed by an exact independent lrs vertex enumeration and by an exact check that H is
the full set of Voronoi-relevant vectors of L9. Min D(v)^2 over G10 \ {0} is >= 7, from my own exact certificates.

## Shared tools
- `fpenum.c` → `fpenum.so` (`gcc -O2 -shared -fPIC -o fpenum.so fpenum.c -lm`): Fincke-Pohst enumeration of every integer c
  with (c-t)^T G (c-t) <= r2, written by me. It uses an exact rational LDL^T of G, converted to float64.
- `lattools.py`: Gram loading, exact LDL, enumeration wrapper (relative/absolute safety margin 1e-12), and `exact_min_dist(y)`.
  `exact_min_dist` takes rational y, finds the float minimum, re-enumerates with radius (float min + 1e-6) and recomputes every
  candidate's distance exactly with Fractions. It then takes the exact minimum and all minimisers. Float errors here are
  about 1e-13, far below the 1e-6 margin, so every point at exact distance <= the true minimum is enumerated.
  Python's `solve_exact` does exact rational Gaussian elimination.
- `test_enum.py`: cross-checks the enumeration against brute force over the bounding box from G^-1 (3 random targets each
  for n=9 and n=10, radius^2 1.8). The point sets were identical in all 6 cases. Further check: shells of E8 (scaled to min
  3) came out as 240 vectors of norm 3 and 2160 of norm 6, as expected.
- `arith.py`: exact constants. The Schur complement of G over its leading 8x8 block is
  [[361/400, -361/800], [-361/800, 361/400]], so s2 = 361/400 and e = -1. U = 4(R9^2 + s2/12) = 34294333/5198400 exactly.
  Lw - U = 15107/5198400 (≈0.002906), so R9^2 may exceed the claim by at most 15107/20793600 ≈ 0.000727.
  7 - U = 2094467/5198400. (sqrt 6.6 + sqrt U)^2 ≈ 26.394 <= 27.

## Task 1: deep-hole falsification for L9 (leading 9x9 block; it equals `lattice_L9.json`'s gram, asserted)
**Method** (`deephole.py`): local ascent of f(x) = min_c |x - c|^2 from uniformly random starts x in [0,1)^9 (lattice
coordinates).
- Each step solves a trust-region LP (scipy HiGHS): maximise t subject to t <= |x-p|^2 + 2(x-p)^T G d for every lattice point p
  with |x-p|^2 <= f(x) + 0.6, and |d_i| <= r. By convexity the LP value is a lower bound on f(x+d) over those points.
- x+d is accepted only if f(x+d), recomputed by full enumeration, increases. Otherwise r is divided by 4, and the loop stops
  at r < 1e-11.
- At convergence, I take the nearest points (within 1e-7) and choose 9 affinely independent ones. I solve the equidistance
  system exactly over the rationals, then run `exact_min_dist` on the solution, which is a complete enumeration with exact
  arithmetic.
- Only values that pass the exact check are recorded. Snap failures: 0.

**Commands:** `python3 deephole.py 9 1 200 big/test9.json` (test) and `python3 deephole.py 9 101 20000 big/dh9_s101.json`
(log: `dh9_s101.log`, 1626 s).

**Results** (20,000 starts, plus the 200-start test): 443 distinct exact local-maximum values. The largest value found is
**32730481/20793600** (≈1.574065145), hit 383 times, with 19 nearest lattice points. **This equals the claim, and nothing
larger was found.** The next values are 32380681/20793600, 10740727/6931200, 128740249/83174400, 1004633/649800 and
32075881/20793600. They agree with the producers' `top_vertex_norms`.

**vertex_max check** (`python3 check_vertex_max.py`):
- |y|^2 = 32730481/20793600, and the exact min over Z^9 of (c-y)G(c-y) = 32730481/20793600. So no lattice point is closer
  than 0.
- y has 19 nearest lattice points, 0 among them, with affine rank 9. An LP gives barycentric weights with minimum ≈0.034 > 0,
  so y lies inside the convex hull of its nearest points and is a strict local maximum.
- Of the 18 nonzero nearest vectors, 17 are in H. The 18th, (-3,-2,-2,-1,1,-1,1,-2,0) with norm 6, is not Voronoi-relevant:
  it lies in a class of size 16. This matches the producers' max_tight = 17. It is not an inconsistency.

**Extra completeness spot check** (`python3 vcompare.py big/lrs_canon.txt - big/dh9_s101.json big/test9.json`,
`vcompare_final.log`): for every exact local maximum y found, every translate y - p (p a nearest point) is a vertex of Vor(0).
All 4833 + 1210 of these derived vertices are present in the vertex list; 0 were missing.

## Task 2: deep-hole search for L10 (full G)
**Command:** same method, `python3 deephole.py 10 201 20000 big/dh10_s201.json` and `python3 deephole.py 10 202 20000 big/dh10_s202.json`.

**Done differently:** a container restart killed both runs. Seed 201 completed 15,000 starts and seed 202 completed 2,600
(17,600 in total; the JSON snapshots and logs survived). I did not restart them.

**Results:** 2027 and 948 distinct exact local-maximum values per seed. The largest value found is **24660631/15595200**
(≈1.5812962), hit 53 + 9 times, with 17 nearest points. I re-verified it exactly with `exact_min_dist`; the representative y
is in `big/dh10_s201.json`. The next values are 3080807/1949400, 2523/1600 and 24583081/15595200.
- It is below the strip bound 34294333/20793600 ≈ 1.6492735 by 169619/2495232 ≈ 0.068.
- 4R^2 ≥ 24660631/3898800 ≈ 6.3252, which is < 6.6 and < U.
- This is a search, so it gives only a lower bound on R(L10)^2. **No contradiction.**

## Task 3: separation sanity check
**Command:** `python3 relevant.py 10 7.0 - big/rel10.json`, then `python3 sep.py` (output in `sep_results.json`).
- **Vor(L10), exactly:** I enumerated all L10 vectors with |v|^2 <= 7 (11,491 vectors) and took exact norms. All 1023
  nonzero classes of L10/2L10 are hit, so each class minimum (max 6) is exact and complete. Voronoi's criterion then gives
  **1626 relevant vectors**, and Vor(L10) = {x : 2x·h <= h·h for these h} exactly.
- **G10 vectors:** I enumerated in G10 coordinates with Gram S G S^T and exact norms. |det sub| = 28812. There are
  **330 nonzero v with |v|^2 < 27** (165 up to sign), with min norm 3191/200 = 15.955.
- **Distance to Vor(L10):** for each v, the QP min |v/2 - y|^2 over Vor(L10) was solved with SLSQP in Euclidean coordinates.
  The active-set multipliers were recovered by NNLS and rationalised (denominator <= 1e8). Each rationalised multiplier set
  was turned into an **exact rational lower-bound certificate**: D(v)^2 >= 4(w·v/2 - beta)^2 / (w·w), with w = sum mu_h h and
  beta = sum mu_h h·h/2. This is valid for any mu >= 0 and any lattice vectors h.
- **Result:** the exact lower bound exists for all 165 classes. **min over v of the exact lower bound is exactly 7**, reached
  by the norm-21 vectors (the numeric QP value is also 7.000000000). The numeric value and the exact bound differ by at most
  2e-14 for every v.
- So min D(v)^2 = 7 for |v|^2 < 27. It is >= 7 rigorously, and = 7 numerically, consistent with a certified 7.
- For |v|^2 >= 27, D(v) >= |v| - diam, which gives > 6.6 given diam^2 <= U.
- Compared with the targets: 7 > Lw = 6.6 > U. **No contradiction.**
- Caveat: 28 of the 165 SLSQP runs reported "not success", even though their objective matches the exact lower bound to
  2e-14. The conclusion uses only the exact lower bounds, so this does not matter. I did not separately verify an exact
  primal (upper-bound) point; the equality "= 7" is numeric.

## Task 4: independent exact completeness check of the L9 vertex list
**(a) Full independent vertex enumeration with lrs (reverse search; finished).**
- `apt-get install -y lrslib` installed lrslib 7.1b. `python3 mk_lrs.py .../lattice_L9.covrad.json L9P.ine` builds integer
  rows (D = 2400): b = D h^T G h, A = -2D (Gh)^T. H has 692 distinct vectors and is symmetric under -I. No symmetry was used.
- Run: `ulimit -v 8000000; time timeout 21600 nice -n 5 lrs L9P.ine big/L9P.ext`, single core, log in `lrs_run.log`.
  lrs moved to GMP arithmetic automatically and **finished with exit 0**: 11m25s user CPU, about 19 MB RAM.
- lrs reports `vertices=1031456 rays=0 bases=1750826`, so P is bounded and has **1,031,456 vertices**, matching the claim.
- Comparison: `python3 canon.py lrs big/L9P.ext big/lrs_canon.txt` and
  `python3 canon.py dcn .../lattice_L9.vertices.txt.xz big/prod_canon.txt` reduce both lists to canonical "D c1..c9" form.
  `python3 vcompare.py big/lrs_canon.txt big/prod_canon.txt ...` (`vcompare.log`) gives **equal sets: True** (0 vertices in
  one list but not the other).
- My own exact norms give **max |x|^2 = 32730481/20793600**, reached by 152 vertices. Next are 822 at 32380681/20793600,
  96 at 10740727/6931200, 384 at 128740249/83174400 and 288 at 171555307/110899200, the same as the producers' list. The
  set is closed under -I.

**(b) H = the Voronoi-relevant vectors of L9, exactly** (`python3 relevant.py 9 6.5 .../lattice_L9.covrad.json big/rel9.json`).
- I enumerated 4061 vectors with |v|^2 <= 6.5. All 511 nonzero classes of L9/2L9 are hit, and the maximum class minimum is 6.
  The argument is exact: each class minimum is <= 6 < 6.5, so all minimal vectors of every class were enumerated, with
  exact integer norms scaled by 2400.
- The class-size histogram is {2: 346, 4: 27, 6: 5, 16: 133}, the same as the producers'.
- The relevant set has **692 vectors and equals H exactly** (0 missing, 0 extra).
- So P = Vor(L9), and with (a), **R(L9)^2 = 32730481/20793600 exactly**, by a pipeline independent of Normaliz/PPL and of
  the producers' scripts.

## Deviations and notes
- Tasks 1 and 4 used the full 20,000-start L9 search, and task 4 used lrs without symmetry. Task 2 was cut to 17,600 starts
  by the container restart and not resumed.
- Cores: lrs and one search ran together (2 cores). For about 3 minutes (00:20–00:25 UTC) `canon.py` on the producer
  vertex file ran as a third process of mine, so I briefly used 3 cores.
- Packages: `pip install scipy`, `apt-get update && apt-get install -y lrslib`. After the restart scipy was still importable
  and fpenum.so still loaded (checked); nothing was reinstalled.
- `review/indep/big/` holds large outputs (lrs output 122 MB, canonical lists 66 MB each, search JSONs). It has its own
  `.gitignore` (`*`) so it is not committed by accident. Delete it or keep it as needed.
- Not done (not requested): an exact covering radius of L10 by vertex enumeration of the 1626-facet Voronoi cell.
