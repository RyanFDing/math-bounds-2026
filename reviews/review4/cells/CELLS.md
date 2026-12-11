# review4 / cells: independent check of the K12 Delaunay certificate (k12_holes.json + k12_simplex{9,15}.txt.xz)

Written by the review4 lead from SPEC14.md (Lemma B and the certificate format) and the raw files only. No producer code (r12/*.py)
and no verifier code (r12/verify14/) was opened or reused. Tools: own C (enum.c), own Python (Fraction / int, python-flint for
exact integer determinants and ranks), lrslib 7.1 (apt) as an independent second method for facets and volumes.

## Result: PASS (all four certificate conditions, plus face-to-face tiling, plus exact volumes by two methods)

| check | how | result |
|---|---|---|
| input | `mkcentres.py`: 4 types, r2*den^2 integer | deep 8/3 den 3 (252), shallow 2 den 3 (224), 56/27 den 9 (326592), 52/25 den 15 (108864): 435932 centres |
| (i) emptiness | `enum.c`: Fincke-Pohst (doubles, slack 1e-9) around every centre, then EXACT integer test Q = (den p - a)^T G (den p - a) vs R = r2 den^2 | 0 lattice points strictly inside any sphere; min Q = R for every centre (the radius is the true nearest distance) |
| (i) float-free | `exact_fp.py` / `exact_fp_all.py`: Fincke-Pohst in Fractions (exact LDL, exact bounds); vertex sets compared point-for-point with enum.c | see below (all centres) |
| (ii) spanning | affine rank of P_z (Bareiss, __int128) | rank 12 for all 435932; |P_z| = 81 / 18 / 13 / 13 by type |
| (iii) distinct mod K12 | `distinct.py`: residues of 45 z mod 45 | 435932 distinct; every centre in lowest terms with the stated den |
| deep in K12* | G12 a == 0 mod 3 for the 252 deep (and the 224 shallow) centres | all integral |
| congruence | `isom.py`: for each deep cell j an affine map x -> U x + b, U integer, U^T G U = G, b integer, mapping P_0 onto P_j exactly (backtracking on squared distances); same for shallow cells from cell 252 | all 252 deep cells are lattice-isometric to deep cell 0; all 224 shallow to cell 252; all |det U| = 1 |
| reference facets | lrs facets of cell 0 and 252, each validated exactly (valid on P, tight set of affine rank 11, z strictly inside, distinct); non-simplicial facets re-done by own DD (`dd.py`, tested in `test_dd.py` vs brute force); completeness: every ridge lies in exactly 2 listed facets (`ref_cell_check.py`) | deep: 18774 facets (17064 with 12 vertices, 1440 with 18, 270 with 30); 267624 ridges, all multiplicity 2. shallow: 729 simplicial facets, 4374 ridges, all multiplicity 2 |
| (iv) volumes | simplices: exact |det| (enum.c); deep/shallow: own triangulation (pyramids from z over the facets, non-simplicial facets pulled with own DD; 2557530 simplices for the deep cell), transported by the unimodular isometries; lrs volume per cell as second method | deep 1894104, shallow 729, simplices 3 (326592) and 5 (108864); total 252*1894104 + 224*729 + 326592*3 + 108864*5 = 479001600 = 12! EXACTLY |
| face-to-face | `facet_match.py`: all facets of all cells, canonical mod K12 translation; deep/shallow facets via the isometries | 10124352 simplicial facet occurrences -> 5062176 classes, all multiplicity 2; 430920 non-simplicial occurrences -> 215460 classes, all multiplicity 2. PASS |

Consequences (proved in SPEC14 Lemma B; re-derived by the lead): Claim 1 (interior-disjoint) follows from (i)+(iii); Claim 2
(cover) follows twice: from the volume identity (iv) and, independently of volumes, from the face-to-face pairing (union closed,
every facet covered from both sides, so the union's boundary lies in the codim-2 skeleton, whose complement is connected). Hence the
listed cells are exactly the Delaunay tiling of K12: Rd2 = max r2 = 8/3 (covering radius^2 of K12), deep holes = the 252 listed
classes (all in K12*), every other cell has r2 <= 52/25 (NB SPEC14 says "Rs2 ... (claimed 56/27)" in one place and "Rs2 = 52/25"
in another; the max of the non-deep r2 is 52/25).

Float use: only enum.c's search (slack 1e-9 on radii >= 2, integer final decision; any point with Q < R has Q <= R-1, i.e. a margin
>= 1/225 in r^2); removed by the float-free Fraction re-run of all centres.
