# Review of the claim chi(R^11) <= 115248 (prestige-geo, branch cloud-prestige-geo @ 244be32)

Run review3, 2026-12-10 (Opus lead). Adversarial review: the claim was assumed wrong until shown otherwise. No producer or verify3 code was reused; all checks below were written for this review from SPEC11.md / SPEC.md / FORMATS.md and the raw data files (`chrom/lattice_28812.json`, `chrom/d11/lattice_115248.json`, `chrom/d11/dcert_115248.json`, `chrom/covrad/outL10_28812/L10_28812.covrad.json`, `chrom/W_isometry.json`). The producer's 948 MB vertex file is not in git, so the vertex list was regenerated from scratch, twice and by two methods that share no code.

## Verdict: HOLDS.

Every load-bearing step was rechecked with independent exact code and passed. The step named as weakest (the 10-dim base) was redone two ways that share no code with the producers or with each other: my own adjacency BFS and lrs reverse search. Both give the **identical** vertex set of the 11,416,296 vertices, with the exact squared covering radius claimed. I found no mathematical or computational defect. The remaining issues are documentation and provenance (table below).

- **10-dim base, exact covering-radius bound.** My own exact breadth-first search on the vertex graph of P = {x : 2x.h <= h.h, h in H} (H = the 1626 facet vectors) modulo C6 = <W, -I> finds:
  - **11,416,296 vertices**: 1,902,716 orbits, all of size 6, all in P exactly;
  - exact max x^T G x = **24660631/15595200**, attained at 306 vertices;
  - 124,752,168 directed edges, the same count the producer reports.
  This equals the claimed R2_upper, so R(L10)^2 <= 24660631/15595200.
- **1-dim lamination lemma.** I wrote the full proof (`lemma/LEMMA.md`) and checked all its inputs exactly: the leading block equals G10, t2 = 19/40 > 0, and the laminated basis reproduces G11 exactly. So diam(V)^2 <= U11 = 26512561/3898800 ≈ 6.800185 <= U = 69/10. The dcert's U stays valid for any R(L10)^2 <= 257/160 ≈ 1.60625 (true value ≈ 1.58130).
- **Separation and cutoff-28 enumeration.** An Opus subagent wrote its own exact code (`sep/SEP.md`).
  - Four independent exact counts find the same **506 vectors = 253 sign pairs** with v.v < 28.
  - All 253 certificates are valid. The min certified D^2 = **7** exactly; it is tight, attained by the 120 horizontal norm-21 vectors.
  - Lw = 139/20 > U = 69/10; 28 >= (√Lw + √U)^2 holds exactly.
- **Colour count.** |det sub| = **115248** = 4 · 28812 (det of the base sub = 28812). The colouring lemma is applied correctly (LEMMA.md step 4).
- **Previous best from files:** 137781 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, 2026-11-25, unrefereed). The repository only cites it, in records/chrom/README.md, SPEC11.md, REPORT.md ("Ryan's literature check 12-08") and missions/next3.md ("via joacibb/hadwiger-nelson-leech-R26-R30 paper.tex"). No copy of the record or the paper is in the repository, so I can confirm it only as cited, not from a primary source. Before it: 3^11 = 177147. Gain if the citation is right: -22533 (-16.4%).

## Issues, ranked by severity

| # | severity | where | issue |
|---|---|---|---|
| 1 | medium (claim framing) | records/chrom/README.md third section ("Previous: 137781 …", "-16.4%") | **The previous best can be confirmed only as a citation.** The repository has no copy of the Zenodo record or the paper (see the verdict bullet). 115248 is below 137781 either way, but the size of the gain depends on that unchecked citation. |
| 2 | low (reproducibility) | README step 3 ("Vertex file (948 MB, not in git) sha256 92620e1a…") | The vertex file is not in git, and the published sha256 is of an **unsorted** file whose line order depends on the run, so a third party cannot compare against it. This review regenerated the set twice. The sha256 of the sorted int64 [D, C] rows (lowest terms) is 74d045c641caee9f3c13ff05b754f82932e7e70fb1e7ce65c6fb64d22ac73686 (`closure/compare.log`). Better to publish a canonical (sorted, lowest-terms) hash, or the 1,902,716 orbit representatives. |
| 3 | low (documentation) | README step 3 "independent checks … complete_check2.py" | As in review2 issue 2, the producers' closure check uses the same method as their BFS (PPL tangent cones), so it is not method-independent. **Moot now:** my BFS uses its own exact DD (no PPL), and lrs is a different algorithm (reverse search). |
| 4 | low (documentation) | FORMATS.md part 1 | FORMATS.md names the facet key `facets`, but the covrad files use `facet_vectors` (also noted by verify3). |
| 5 | info (margins) | dcert_115248.json | diam^2 <= 6.800185 <= U = 6.9 < Lw = 6.95 <= min D^2 = 7 (tight, exact). The margins are small but exact, and no floating point is involved in any decision. The real separation is 7 vs 6.8002. |
| 6 | info (proof economy) | SPEC11.md lemma | diam(V) <= 2 R(L11) <= 2 sqrt(R(L10)^2 + t2/4) may be loose, which costs only slack. The lemma is correct as stated (proof in `lemma/LEMMA.md`). |
| 7 | info (scope) | README "Construction (theirs …, rationalised by us)" | The proof covers exactly the rational lattice in `lattice_115248.json` (c rounded to 1/480, t^2 = 19/40), which is all the bound needs. |

## What was checked, how, and the result

| step | how (all exact; own code) | result |
|---|---|---|
| (1a) 10-dim vertex list, method A | `closure/own_bfs.py`: BFS on the graph of P mod C6 from one vertex. Edges at each orbit rep = extreme rays of the tangent cone by my own exact double description (`closure/dd.py`, Python integers, combinatorial adjacency). Each far endpoint is certified exactly (it is in P, the chosen row is tight there, and A_r.d < 0), with an exact ratio-test fallback (never needed). W is checked exactly: W^T G W = G, W^2+W+I = 0, W permutes H; H = -H. Completeness: Balinski connectivity, and C6 acts by graph automorphisms. | 1,902,716 orbits, all of size 6 → **11,416,296 vertices**; 0 non-vertices; max tight rows 18; 2011 s on 2 cores |
| (1b) 10-dim vertex list, method B | mplrs (lrslib 0.71b, built from the Ubuntu source package, OpenMPI, 4 workers) on my own H-representation of the 1626 rows in lattice coordinates (`lrs/mkine.py`, `lrs/L10P.ine`) | `vertices=11416296 rays=0 bases=19873545`, 12785 s (`lrs/mplrs_totals.txt`) |
| (1c) A = B | `closure/compare.py`: exact comparison of the sorted int64 [D, C] rows in lowest terms | **IDENTICAL SETS** (`closure/compare.log`) |
| (1d) checks on the lrs list | `closure/check_list.py`: no duplicates; every point satisfies all 1626 rows exactly; every point has >= 10 tight rows (rank 10 certified on all orbit reps by the BFS DD); set invariant under W^k and -I; exact max | 0 duplicates; min slack 0 (all in P); 0 points with < 10 tight rows (tight-row histogram 10..18 in `lrs/check_list_lrs.log`); invariant under all 6 group elements (0 missing images); 1,902,716 orbits of size 6; max **24660631/15595200** at 306 points |
| (1e) exact covering-radius bound | max x^T G x over the vertices, with a float prefilter (window 1e-9) and then Fractions | **24660631/15595200** ≈ 1.5812962, at 306 vertices (51 orbits); equals the claimed R2_upper |
| (1f) DD validation | `closure/test_dd.py` (random degenerate cones) and `closure/dd_realcones.py` (49 real tangent cones of P with 10–14 tight rows): DD vs brute force over all 9-subsets in Fractions | all agree (`closure/dd_realcones.log`) |
| (1g) negative control | closure check on a partial lrs list (first 89,175 points) | missing endpoints and missing C6 images are detected, as they should be |
| (2) lamination lemma | full proof (`lemma/LEMMA.md`); `lemma/lemma_check.py`: G11 symmetric PD; leading block = G10; c = G10^{-1}g = file c; t2 = 19/40 = last LDL pivot; laminated basis reproduces G11 | correct; U11 = 26512561/3898800 <= 69/10 |
| (3) separation, cutoff 28 | subagent (Opus, effort high), own exact LLL + Fincke-Pohst, flint-Gram LLL + FP, layer decomposition, exhaustive box (64M points) | 506 vectors = 253 pairs (all four counts); 253/253 certificates valid; min D^2 = 7 exactly; negative controls fail as they should (`sep/SEP.md`) |
| (4) colour count | exact determinant (own elimination and flint) | \|det sub\| = 115248 = 4 · 28812 |
| colouring lemma | re-derived (LEMMA.md step 4; D(v) = dist(V, V+v); cutoff argument D(v) >= \|v\| - diam) | correct |

## Commands run by the lead (verbatim where short; from /home/user/idea-loop unless noted)

- `git fetch origin main cloud-prestige-geo`; `git show origin/main:missions/review3.md`; `git checkout -b cloud-review3 origin/cloud-prestige-geo`; `git fetch -q origin cloud-review2`; `git show origin/cloud-review2:review2/REVIEW.md`
- `apt-get update`; `apt-get install -y -q lrslib libgmp-dev mpich`; `pip install -q python-flint gmpy2 numpy`; `pip download lrslib` (an unrelated PyPI package; the three wheels it dropped into prestige-geo/ were deleted unused)
- `sed -i 's/^Types: deb$/Types: deb deb-src/' /etc/apt/sources.list.d/ubuntu.sources`; `apt-get update`; `apt-get source lrslib` (into review3/big/src, not in git); `make mplrs` (MPICH build: the MPICH launcher is broken in this container, every rank saw size 1); `apt-get install -y -q openmpi-bin libopenmpi-dev`; `make mplrs mpicxx=mpicc.openmpi`
- `python3 review3/lrs/mksector.py`, then `lrs piece{0,1,2}.ine` (abandoned and killed after ~3 min, see deviations)
- in review3/: `python3 lrs/mkine.py ../prestige-geo/chrom/covrad/outL10_28812/L10_28812.covrad.json big/L10P.ine`
- in review3/big/: `mpirun.openmpi --oversubscribe -np 5 …/mplrs L10P.ine L10P.ext` (killed after 3 min, too slow with maxc 50), then `mpirun.openmpi --oversubscribe --mca mpi_yield_when_idle 1 -np 6 src/lrslib-0.71b/mplrs -maxc 2000 L10P.ine L10P.ext` (the final run)
- in review3/: `python3 lemma/lemma_check.py 24660631/15595200`; `python3 lrs/parse.py big/L10P_try1.ext big/try1.npy 2`; `python3 closure/check_list.py big/try1.npy big/try1_reps.npy`; `python3 closure/closure.py big/try1.npy big/try1_sample.npy 0 1 big/try1_closure.json` (tests and negative control); `python3 closure/test_dd.py 1 12`, `3 8`, `5 3`
- `python3 closure/own_bfs.py 25992,53531,39423,29449,14645,-7064,22385,-8713,37189,15528,2664 big/bfs_reps.npy 2` (start = an lrs vertex, re-verified exactly inside the script); inline orbit/membership check (`closure/bfs_orbitcheck.log`); `python3 closure/dd_realcones.py`
- `python3 lrs/parse.py big/L10P.ext big/all.npy 4`; `python3 closure/compare.py big/bfs_reps.npy big/all.npy`; `python3 closure/check_list.py big/all.npy big/lrs_reps.npy`
- greps of the repository for 137781 / Pullagurla / 24533701; waits with `until …; do sleep …; done`; git add/commit/push to `cloud-review3` only.

## Deviations and skipped items

- **No Fable anywhere.** One subagent was used: Opus at effort high, for the separation/enumeration/index check. It got the "follow as worded / report deviations and commands" rule, plus: no commits, nothing outward, no edits to prestige-geo/, and no reading of producer or verify3 .py files. Its commands and deviations are listed in `sep/SEP.md`. It also ran 6(b) (exact upper bounds on D^2) for all 253 vectors rather than one, and it redesigned one negative control (Lw = 6.96 legitimately passes; it used 7.01).
- **First lrs attempt abandoned.** I first split P into 3 pieces covering a C6 fundamental sector, to parallelise plain lrs. The cut planes created ~99.6% artificial vertices, so I killed it after ~3 minutes and enumerated the uncut polytope with mplrs instead.
- **The planned closure check of the lrs list (`closure/closure.py`) was not run on the full list.** It became redundant: my BFS is that closure, run from a single vertex, and its set equals the lrs set exactly. The script was used only for tests and the negative control.
- **The BFS start vertex was taken from the first lrs output**, then re-verified exactly (in P, tight rank 10). Any vertex would do.
- **The producer's vertex file was not compared.** It is not in git, and its sha256 is of an unsorted file. My comparison is BFS vs lrs.
- **System changes in this container:** I enabled deb-src in the apt sources and installed lrslib, mpich, openmpi and python-flint. Nothing outside the container, and nothing pushed except branch cloud-review3.
- **The previous best (137781) was checked from repository files only**, as the mission specified. No web lookup was made.

