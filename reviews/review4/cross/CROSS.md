# review4 / cross: an independent cross-check of the K12 holes and covering radius

## Result

**The claim holds. I found no defect.**

R(K12)^2 = 8/3 exactly. I proved this without using the producer's certificate. The method was a random search, then closure under automorphisms, then an exact volume sum.

- **Deep holes.** There are exactly 252 deep holes per period, all in K12*. They are exactly the 252 cosets of K12*/K12 whose minimal norm is 8/3.
- **Other Voronoi vertices.** Every other Voronoi vertex has r2 at most 52/25.
- **Cell types per period:**

| r2 | Cells per period | Vertices per cell | Normalised volume | Centre inside its cell (local max) | Centre in K12* |
|---|---|---|---|---|---|
| 8/3 (deep) | 252 | 81 | 1894104 | yes | yes |
| 2 (shallow) | 224 | 18 | 729 | yes | yes |
| 56/27 (simplex) | 326592 | 13 | 3 | no (strictly outside) | no |
| 52/25 (simplex) | 108864 | 13 | 5 | yes | no |

- **Volume sum.** 252·1894104 + 224·729 + 326592·3 + 108864·5 = 479001600 = 12!.

Only after this did I compare with the producer's lists. My centre sets and the producer's lists are equal as sets (435932 centres, no extras on either side, same r2 throughout). All 615 classes that the random search hit directly are listed with the same r2. The search found no centre that is missing from the lists, and no local maximum with r2 > 8/3.

### Why this is a proof and not only evidence

1. Every class found by the search was confirmed exactly (step 3 below):
   - an empty sphere: no lattice point strictly closer;
   - an affinely spanning P_z, so it is a Voronoi vertex and a Delaunay cell.
2. Automorphisms of K12 are integer matrices M with M^T G M = G, checked exactly. Each orbit element is therefore also a Delaunay centre with the same r2 and the same normalised volume.
3. Distinct centres mod K12 give cells that are distinct and have disjoint interiors.
4. The total volume of the cells I generated equals the covolume, 12! in normalised lattice coordinates.

From these, the cells tile R^12. So every Voronoi vertex is in my list, and R^2 = max r2 = 8/3.

This uses the same completeness criterion as the producer (a volume sum). The rest is independent of the producer:
- the cells were generated differently (random search plus symmetry, not a walk);
- I wrote all the code from scratch;
- the deep and shallow volumes come from lrs, not from the producer.

## 1. Identifying the lattice (`t1_lattice.py`, `t1_lattice.log`)

The basis_zw6 rows are taken as Z[w]^6 coordinates, with |x + y·w|^2 = x^2 − xy + y^2 in each coordinate.

- **Gram.** The Gram matrix recomputed exactly from these rows equals `gram`.
- **Determinant and index.** det = 729. The integer basis matrix has det 64, so the index in Z[w]^6 is 64.
- **Construction.** The lattice contains 2·Z[w]^6 and is closed under multiplication by w, so it is a Z[w]-module. Its residue code mod 2 is F4-linear with 64 words. The weight distribution is 1, 45 (weight 4), 18 (weight 6), and the code is Hermitian self-orthogonal (so self-dual). That is a [6,3,4] code over F4, which is the hexacode.
  - The uniqueness of the [6,3,4] F4 code up to equivalence is my recollection and was not verified here.
  - The lattice is the full preimage of this code (index 4^6/64 = 64). The stated construction "v mod 2 in hexacode" is therefore correct, with this coordinate form of the hexacode.
- **Theta series.** Exact enumeration gives norm counts 0: 1, 4: 756, 6: 4032. So the minimal norm is 4 and the kissing number is 756.
- **Dual quotient.** The Smith invariants of the Gram matrix are 1^6 3^6, so K12*/K12 = (Z/3)^6. Also 3·G^{-1} is integral with det 729, consistent with K12 being 3-modular.

## 2. Literature in the repository

I ran `git grep` over all 7 local and remote refs, and `grep -r` over the working tree, excluding the forbidden paths. No file states the K12 covering radius or deep holes from the literature, and no file cites SPLAG or Conway–Sloane on K12. The only statements are the claim's own:

- `r12/records/chi14/README.md:9`: "exact Delaunay structure of K12 (deep holes r^2 = 8/3, all in K12*; every other hole r^2 <= 52/25 ...)"
- `r12/records/chi14/README.md:12`: "252 deep (r^2 8/3) + 224 shallow (r^2 2) + 326592 simplices (r^2 56/27) + 108864 simplices (r^2 52/25) per period".
- The same statements appear in `r12/records/chi14/SPEC14.md` / `r12/SPEC14.md` (Lemma B, certificate format).
- `missions/review4.md:8` asks for a cross-check against "known K12 covering radius from the literature in files", but there is none in the files.

**Unverified recollection (from memory, not checked):** Conway & Sloane, "The Coxeter–Todd lattice, the Mitchell group, and related sphere packings" (Math. Proc. Cambridge Philos. Soc., 1983), determined the holes of K12, and SPLAG ch. 4 §9 discusses K12. I do not reliably remember the published covering-radius value, so I make no literature comparison.

## 3. Independent hole search (`walk.py`, `confirm.py`, `run_search.py`; log `search_log_1001.txt`, data `search_classes_1001.json`)

### Delaunay-cell location

For a point x, I find the Delaunay cell containing x with my own simplex method on this problem:

min Σ λ_p |p|^2 subject to Σ λ_p (p, 1) = (x, 1), λ ≥ 0, over all p in K12 (column generation).

- The dual of this problem is: maximise r^2 − |x − z|^2 over empty spheres (z, r).
- The start is the Kuhn simplex of x.
- The pricing step is a closest-vector search at the current circumcentre: the entering lattice point is the one closest to z.
- The method stops when no lattice point lies strictly inside the circumsphere.

The location step uses floats. The result is snapped to the exact rational circumcentre of the final 13 basis points.

### Climbing

Climbing iterates x → z(x + 1e-6·noise). The squared distance d^2 does not decrease along this map (I proved this in the notes: d(x)^2 ≤ r^2 − |x − z|^2 for x in the cell). The iteration stops at a centre whose own cell contains it.

I climbed from every sample whose centre was not exactly confirmed to be inside its cell.

### Exact confirmation of each class (`confirm.py`)

- **Enumeration.** Fincke–Pohst over the exact rational LDL^T of G. Pruning is exact (Fraction). Integer ranges come from a float sqrt, widened by ±1 and then filtered exactly, so the enumeration is exhaustive. It lists all u with |u − z|^2 ≤ r2.
- **Checks:**
  - no point has |u − z|^2 < r2;
  - P_z is the set at exactly r2;
  - the affine rank of P_z is 12;
  - G z is integral (z in K12*);
  - the local-max test: exact barycentric coordinates for 13-point cells; for larger cells, the barycentre of P_z must equal z exactly.

### Samples (seed 1001)

- 20000 uniform points (U);
- 3000 points near 0 (V);
- 10000 points near midpoints of minimal vectors (E);
- 3000 points near random K12* points (K);
- 77 climbs.

Every class found passed exact confirmation, with 0 points inside and rank 12:

| r2 | Distinct classes found | \|P_z\| | Centre in int conv P_z | In K12* |
|---|---|---|---|---|
| 8/3 | 252 (all) | 81 | yes (barycentre = z) | yes |
| 2 | 222 (of 224) | 18 | yes (barycentre = z) | yes |
| 52/25 | 64 | 13 | yes (all barycentric coords > 0) | no |
| 56/27 | 77 | 13 | no (some barycentric coord < 0) | no |

No r2 above 8/3 was ever found. All 77 climbs, which started at 56/27 centres, ended at deep holes.

### Volume-weighted tally (U, 20000 uniform points)

The expected counts come from the exact volumes in step 6.

| r2 | Observed | Expected |
|---|---|---|
| 8/3 | 19935 | 19929.5 |
| 52/25 | 28 | 22.7 |
| 56/27 | 29 | 40.9 (about −1.9σ) |
| 2 | 8 | 6.8 |

The other schemes (counts by r2):

| Scheme | 8/3 | 52/25 | 56/27 | 2 |
|---|---|---|---|---|
| V | 2985 | 4 | 8 | 3 |
| E | 9922 | 32 | 40 | 6 |
| K | 2076 | — | — | 924 |

## 4. Deep holes and K12*/K12 (`cosets.py`, `cosets.log`, `cosets.json`)

The exact minimal norm of each of the 729 cosets:

| Minimal norm | Number of cosets | Minimal vectors per coset |
|---|---|---|
| 0 | 1 | — |
| 4/3 | 252 | 3 |
| 2 | 224 | 18 |
| 8/3 | 252 | 81 |

No coset has minimal norm above 8/3.

- **Norm 8/3 cosets.** Each of the 252 points has an 81-point P_z with rank 12, z in int conv P_z and 0 points inside. Each is therefore a Voronoi vertex and a strict local maximum of the distance to K12.
- **Norm 2 cosets.** The 224 points have the same properties with 18 points; these are the shallow holes.
- **Count.** 252 classes mod K12 attain distance^2 8/3. This matches 252.
- **Same sets.** The deep orbit from step 5 equals the set of norm-8/3 cosets, and the shallow orbit equals the set of norm-2 cosets (`sanity.log`).

Why the points of K12* at distance^2 8/3 are exactly the deep holes:
- A point at distance^2 equal to R^2 is a deep hole by definition, and R^2 = 8/3 by the tiling proof. So every such point of K12* is a deep hole.
- Conversely, the tiling shows that the only Voronoi vertices with r2 = 8/3 are the 252 deep classes. These all lie in K12* (G z is integral) and are exactly these cosets.
- Local maximality alone (z in int conv P_z) does not give this: the r2 = 2 and r2 = 52/25 centres are also strict local maxima. The global statement needs the tiling.

## 5. Symmetry orbits and exact volumes (`aut.py`, `aut_gens.json`, `orbits_vol.py`, `orbits_1001.json`, `lrs_volumes.txt`)

- **Automorphisms.** I generated 6 random automorphisms by backtracking. Each maps the basis to minimal vectors with the same Gram matrix, and M^T G M = G was checked exactly. The group they generate acts transitively on the 756 minimal vectors.
- **Orbits.** The orbits on classes mod K12 of all 615 found classes give exactly 4 orbits, of sizes 252 (8/3), 224 (2), 326592 (56/27, denominator 9) and 108864 (52/25, denominator 15).
- **Volumes.**
  - Simplices: |det|, giving 3 and 5.
  - Deep cell: lrs volume = 2923/739200, which is normalised 1894104 (18774 facets).
  - Shallow cell: lrs volume = 3/1971200, which is normalised 729 (729 facets).
- **Sum.** Σ |orbit|·normvol = 479001600 = 12!.
- **Spot checks of the automorphism code (`sanity.py`).** I re-confirmed orbit elements exactly: all 252 deep and all 224 shallow, plus 300 random elements of each simplex orbit. All have 0 inside and rank 12, with the stated volume and interior status.
- **Negative tests (`sanity.py`).**
  - A deep centre moved by 1/1000: 27 points inside, detected.
  - r2 − 10^-6: P_z is empty.
  - r2 + 10^-6: 81 points inside.
  - On 20 random rational centres, exact and float enumeration agree.

## 6. Comparison with the producer lists (done last; `compare.py`, `compare.log`)

- **Lists read:** deep (252) and shallow (224) inline, `k12_simplex9.txt.xz` (326592, r2 56/27) and `k12_simplex15.txt.xz` (108864, r2 52/25). None has duplicates mod den.
- **Search classes:** 615/615 are listed with the same r2, with 0 defects.
- **Full orbits:** every element of each of my 4 orbits is listed with the same r2, and 0 producer centres lie outside my orbits. The two sets are identical.

## Commands run (cwd /home/user/idea-loop or review4/cross; OMP/OPENBLAS threads = 1 from the main search on)

```
git status; ls r12/records/chi14/; python3 -c (print k12_holes.json keys / type metadata, gram, basis_zw6)
python3 -c "import numpy, scipy, flint, gmpy2" (and for each python3* interpreter); pip list; which lrs lp_solve
head README.md; grep -n K12|hole|covering SPEC14.md
git branch -a; for r in refs: git grep -n -I -i -E "<K12/coxeter/covering/deep hole/SPLAG/Conway-Sloane patterns>" $r -- (excl. forbidden paths)
grep -rIil -E "coxeter|K_?12" (working tree, excl. forbidden paths)
python3 t1_lattice.py | tee t1_lattice.log
python3 test_walk.py; python3 test_confirm.py; python3 run_search.py 7 200 200 200 200 (small trial; outputs deleted)
lp_solve (one toy LP; not used further); lrs sq.ine (toy volume test)
nice python3 run_search.py 1001 20000 3000 10000 3000   (first start killed after 30 s and restarted single-threaded)
python3 cosets.py | tee cosets.log
python3 aut.py | tee aut.log
nice python3 orbits_vol.py 1001 > orbits_1001.log   (calls lrs on the deep and shallow cells)
xz -dc k12_simplex9/15.txt.xz | head / wc -l   (format and count; after my search and orbit computation)
python3 compare.py | tee compare.log
python3 sanity.py | tee sanity.log
```

## Deviations and skips

- **Missing libraries.** python-flint and gmpy2 are **not installed** in any interpreter in this container, contrary to the brief, and scipy is not installed either. All exact work uses Python `Fraction`/`int`. Instead of an LP library I wrote my own simplex method (CVP pricing). I tested `lp_solve` once but did not use it.
- **Work beyond the brief.** The brief asked for local search with exact confirmation. I added a completeness proof: automorphism orbits plus an exact lrs or det volume sum. The orbit step generated the full class lists from my own search seeds. It uses the same criterion as the producer (volume sum = 12!) but independent code and an independent generation method.
- **What I had seen before the comparison.** Before my search I read README.md and SPEC14.md, which are allowed. They state the type counts (252/224/326592/108864) and the normalised volumes. I opened `k12_holes.json` only for gram, construction and basis_zw6, plus the type metadata (name, r2, den, list lengths). I did not look at centre values until `compare.py`. One exception: the first summary command printed the first ~600 characters of the deep centre list, and I did not use them.
- **Search result file in git.** `search_log_1001.txt` shows as modified in git. Someone else committed an early copy of it while my search was running; I did not commit anything.
- **Group order.** I did not compute the order of the automorphism group generated by my 6 matrices (Schreier–Sims was skipped). The argument does not need it.
- **Not attempted.** I did not do an lrs vertex enumeration of the Voronoi cell. I did not run a second random-search seed, because the volume sum makes it unnecessary.
- **Cores and timing.** I used 1 core, except the first ~30 s of the search, when numpy might have used BLAS threads before I restarted it with threads = 1. The work finished at about 01:55 PT.
