# Review of the claim chi(R^14) <= 3720087 = 7 * 3^12 (run r12, branch cloud-r12; records in r12/records/chi14/)

Run review4, 2026-12-11 (Opus lead + 3 Opus subagents at effort high; no Fable). Adversarial review: the claim was assumed wrong
until shown otherwise. No producer code (r12/*.py) and no verifier code (r12/verify14/) was opened or reused by the lead or by any
subagent; every check below was written for this review from SPEC14.md, prestige-geo/chrom/SPEC.md, FORMATS.md and the raw data
files (claim14.json, lattice14.json, dcert14.json, k12_holes.json, k12_simplex9.txt.xz, k12_simplex15.txt.xz).

## Verdict: HOLDS.

Every load-bearing step was rechecked with independent exact code and passed. The step named weakest, the K12 hole structure, was
proved three ways that share no code with the producer: (a) the certificate's volume identity, with every cell volume recomputed
exactly; (b) a face-to-face check of the whole tiling, which proves the cover without using volumes; (c) an independent random
search for Delaunay cells by a subagent, closed under K12 automorphisms. All three give exactly the certificate's 435932 cells. No
mathematical or computational defect was found. The issues are documentation only (table below).

- **K12 Delaunay structure (Lemma B): PASS.** R(K12)^2 = 8/3. There are 252 deep-hole classes per period, all in K12*. Every other
  cell has r2 <= 52/25. Details in `cells/CELLS.md` and `cross/CROSS.md`.
- **Lemma C + strip lemma (Lemma D): PASS.** Both are proved in full in `lemma/LEMMA.md`.
  - delta^2 = dist(c_l, K12*)^2 = 2351/3600 for all three edge directions; the lead rechecked this with separate code.
  - The exact closed form is Bnd = Rd2 - delta^2/4 + tau2/4 = 49189/14400.
  - So **diam(V)^2 <= U0 = 4 Rd2 - delta^2 + 4 tau2/3 = 53569/3600 ≈ 14.88028 <= U = 149/10** (margin 71/3600 ≈ 0.0197).
- **Separation: PASS.** Two independent exact enumerations find the same 5274 vectors (2637 pairs) of Gamma14 with v.v < 61. All
  2637 certificates are valid, and the certified min D^2 is about 15.8801392 (exact rational in `sep/SEP.md`), which is >= Lw = 77/5.
  Exact upper bounds show the true min D^2 is about 15.8801392 too (to within 2.7e-12), and D(3u)^2 = 16 exactly. The cutoff 61 >=
  (sqrt Lw + sqrt U)^2 holds exactly.
- **Colour count: PASS.** |det sub| = 3720087 = 7 * 3^12. Gamma14 = {(3k, a, b) : k in Z^12, a ≡ 3b (mod 7)}, so the index is
  3^12 * 7.
- **Chain:** diam(V)^2 <= 14.88028 <= U = 14.9 < Lw = 15.4 <= min D(v)^2 (≈ 15.8801). By Lemma A, **chi(R^14) <= 3720087**.
- **Previous best**, from repository files only (as the mission allows): 4251528 = 8 * 3^12 (Pullagurla / Decomposition.ai, Zenodo
  10.5281/zenodo.24533701, unrefereed). It appears only as a citation; no copy of the record is in the repository. 3720087 is
  531441 less (-12.5%), if that citation is right.

## Issues, ranked by severity

| # | severity | where | issue |
|---|---|---|---|
| 1 | medium (claim framing) | README.md "Previous best: 4251528" | The previous best can be confirmed only as a citation. The repository has no copy of the Zenodo record, and it was not fetched (zenodo is blocked; the mission forbids outward access). 3720087 < 4251528 either way, but the size of the improvement depends on the unchecked citation. Same situation as review3 issue 1. |
| 2 | low (documentation) | SPEC14.md, Data section: "Rs2 := max r2 over the other types (claimed 56/27)" | This is wrong: the max non-deep r2 is 52/25 > 56/27. The format section and README state 52/25 correctly. It does not matter: U0 does not depend on Rs2 for Rs2 below about 2.335 (lemma/CHECK.md). |
| 3 | low (documentation) | SPEC14.md Lemma C, closed form of phi | The outer branches return A (resp. B), but the true maximum is B + tau2 (resp. A + tau2), which is smaller. The formula is a valid upper bound, only conservative, and those branches are never active here (\|A - B\| <= 44/75 < tau2). |
| 4 | low (reproducibility) | README "U0 = 14.8806"; SPEC14 partition bound | The bound depends on how fine the partition is: K = 64 uniform pieces gives 14.9004 > 14.9 and fails; K = 4096 gives 14.880597. The exact closed form 53569/3600 removes the dependence; consider stating it. |
| 5 | info (wording) | SPEC14 Lemma A "diam(V) < min D(v)"; "g is decreasing" | The proof uses the uniform gap U < Lw, which the Conclusion has. g is non-increasing, not decreasing; only that is needed. Lemma D cites a 10-dim write-up; the argument is dimension-free and was re-proved for 14 dimensions (lemma/LEMMA.md). |
| 6 | info (margins) | whole chain | Margins: U - U0 = 0.0197; Lw - U = 0.5; min D^2 - Lw = 0.48. All exact; no floating-point value decides anything. The true 4R(L14)^2 is about 13.22 (float estimate, lemma/CHECK.md), so the diameter bound itself is loose by about 1.66. |
| 7 | info (scope) | README "c ... rationalised" | The proof covers exactly the rational lattice in lattice14.json (c with denominator 120, tau2 = 73/20), which is all the bound needs. |

## What was checked, how, and the result

| step | how (all exact; own code) | result |
|---|---|---|
| (1a) emptiness, all 435932 centres | `cells/enum.c`: Fincke-Pohst around every centre, with an exact integer decision Q = (den p - a)^T G (den p - a) vs R = r2 den^2. Repeated float-free in Fractions (`cells/exact_fp_all.py`), with the vertex sets compared point for point | 0 lattice points strictly inside any sphere; min distance = r exactly for every centre; both runs agree on all 435932 vertex sets (0 mismatches) |
| (1b) spanning | affine rank of P_z (Bareiss) | 12 for every centre; \|P_z\| = 81 / 18 / 13 / 13 |
| (1c) distinct mod K12 | residues of 45z mod 45 | 435932 distinct, all in lowest terms |
| (1d) deep centres in K12* | G12 a ≡ 0 (mod 3) | all 252 (also all 224 shallow) |
| (1e) congruence of cells | `cells/isom.py`: explicit maps x -> Ux + b with U integer, U^T G U = G, b in Z^12, mapping P_0 onto P_j exactly (backtracking on squared distances) | every deep cell is lattice-isometric to deep cell 0, and every shallow cell to shallow cell 252; all \|det U\| = 1 |
| (1f) reference facets | lrs facet lists validated exactly (valid, tight sets of affine rank 11, centre strictly inside, distinct). Non-simplicial facets were redone with own double description (`cells/dd.py`, tested against brute force). Completeness: every ridge lies in exactly 2 listed facets | deep cell: 18774 facets (17064 simplices, 1440 with 18 vertices, 270 with 30); 267624 ridges, all in exactly 2 facets. shallow cell: 729 simplicial facets, 4374 ridges, all in exactly 2 |
| (1g) volumes | simplex cells: exact \|det\| (__int128 Bareiss). Deep/shallow cells: own triangulation (pyramids from z over all facets; non-simplicial facets pulled with own DD; 2557530 simplices for the deep cell), carried to all cells by the unimodular isometries. lrs volume per cell as a second method | deep 1894104, shallow 729, simplices 3 (326592 cells) and 5 (108864 cells). **252·1894104 + 224·729 + 326592·3 + 108864·5 = 479001600 = 12!** exactly. lrs agrees on all 476 deep/shallow cells (volumes and facet counts 18774 / 729; `cells/volume_sum.log`) |
| (1h) face-to-face tiling | `cells/facet_match.py`: every facet of every cell, put in canonical form mod K12 translation | 5062176 simplicial and 215460 non-simplicial facet classes, **every one occurring exactly twice**. With interior-disjointness (from 1a + 1c), this proves the cover without using volumes |
| (1i) independent hole search (subagent X) | own Delaunay-cell location (walk) from 36000+ random/structured points, plus climbs to local maxima; exact confirmation; closure under 6 random exact automorphisms; coset analysis of K12*/K12 | 4 orbits = exactly the certificate's 435932 classes (none missing or extra); max r2 found 8/3; coset min norms 0, 4/3, 2, 8/3 (1/252/224/252); the lattice is K12 (det 729, min 4, kissing 756, hexacode construction confirmed) |
| (2) Lemma A-D proofs (subagent L) | written out in full (`lemma/LEMMA.md`); every inequality checked; Schur complement, c_l, delta_l^2 exact; Bnd by exact closed form and by SPEC14's partition method | S = (73/20)[[1,-1/2],[-1/2,1]] exactly; the third edge is b13+b14; c13, c14 match the file; delta^2 = 2351/3600 (unique minimiser; next value 2651/3600); U0 = 53569/3600 <= 149/10 |
| (2') delta recheck (lead) | `cells/lead_delta.py`: own Fraction Fincke-Pohst on the dual Gram 3G^{-1}, radius 1 | 2351/3600 for b13, b14 and b13+b14 |
| (3) separation (subagent S) | own exact LLL + Fincke-Pohst, and a second enumeration split by layer class (opposite coordinate order, no LLL); exact certificate check per FORMATS part 2; negative controls | 5274 vectors (2637 pairs), identical sets; 2637/2637 certificates valid, none missing or extra; certified min D^2 ≈ 15.88013925 at a layer vector; D(3u)^2 = 16 exactly; every mutated certificate is rejected |
| (4) colour count | own exact determinant | \|det sub\| = 3720087 = 7·3^12 |

Lemma B Claims 1-3 were re-derived by the lead and by subagent L. Claim 1: two cells with distinct centres are separated by the
hyperplane pow_1 = pow_2. Claim 2: by the volume identity, and independently by (1h). Claim 3: for y = sum l_i p_i,
sum l_i |y - p_i|^2 = r2 - |y - z|^2. The closed form of Bnd was checked by the lead by hand. With r1 + r2 = delta and s = r1 - r2,
in the regime where both g values are quadratic, phi = Rd2 - delta^2/4 + tau2/4 - (s^2/4)(1 - delta^2/tau2), which is largest at
s = 0 because delta^2 < tau2. In the flat regime g = Rs2 the value is smaller (about 3.309 vs 3.416).

## Commands run by the lead (from /home/user/idea-loop unless noted; scratch S = the session scratchpad, not in git)

- `git fetch origin main cloud-r12`; `git show origin/main:missions/review4.md`; `git fetch origin cloud-review3 cloud-review2`; `git checkout -b cloud-review4 origin/cloud-r12`; `git show origin/cloud-review3:review3/REVIEW.md`
- `pip install -q python-flint gmpy2 pycddlib` (failed as a whole on pycddlib, so nothing was installed); `apt-get install -y -q lrslib libgmp-dev`; later `pip install -q python-flint gmpy2` (succeeded)
- reads: r12/records/chi14/{README.md, SPEC14.md, claim14.json, lattice14.json}; prestige-geo/chrom/{SPEC.md, FORMATS.md}; heads of the centre files; JSON key summaries of k12_holes.json and dcert14.json; `ls r12/` (file names only); `grep -rl -i "covering radius" --include=*.md`; a grep for K12 covering-radius lines (it printed two r12/REPORT.md lines, lines 59 and 77-78, which state the claim's own hole structure; nothing from the literature)
- in review4/cells: `python3 mkcentres.py S/centres.txt`; `gcc -O2 -o S/enum enum.c -lm`; `S/enum gram12.txt S/all.bin < S/centres.txt > S/all.out`; `python3 extract.py S`; `lrs S/cell252.ext`, `lrs S/cell0.ext`; `python3 facets_check.py S 252|0 …`; `run_lrs_all.sh S asc|desc` (4 workers in total, lock dirs); `python3 distinct.py S`; `python3 exact_fp.py S 3000`; `python3 exact_fp_all.py S 0 220000` and `S 220000 440000`; `python3 isom.py S 0 252 0 isom_deep.json`, `python3 isom.py S 252 476 252 isom_shallow.json`; `python3 test_dd.py`; `python3 ref_cell_check.py S 252`, `S 0`; `python3 facet_match.py S`; `python3 volume_sum.py S 1894104 729`; `python3 lead_delta.py`
- waits with `until …; do sleep …; done`; `uptime`/`ps`; git add/commit/push to `cloud-review4` only.

## Deviations and skipped items

- **No Fable.** Three subagents (Opus, effort high): S (separation, enumeration, index), L (Lemmas A-D, exact U0), X (independent
  deep-hole cross-check). Each got the "follow as worded / report deviations and commands" rule, plus: no commits, nothing outward,
  no reading of producer or verify14 code or of r12/REPORT.md. Their commands and deviations are in sep/SEP.md, lemma/CHECK.md and
  cross/CROSS.md. No Sonnet subagent was used; all checking was judged "checks and judgment" work.
- **My brief to the subagents wrongly said that python-flint and gmpy2 were installed.** My first pip command failed as a whole
  because of pycddlib, so they were not. All three subagents therefore used pure Fraction/int code (this is noted in their reports).
  I installed flint later for my own scripts.
- **lrs (lrslib 7.1, an external tool, not producer code) was used** as the second method for facets and volumes, and for the facet
  lists of the two reference cells. Each of those lists was then validated exactly by my code, and proved complete by my own ridge
  check. The facets of the 18- and 30-vertex faces come from my own DD. Subagent X also used lrs for volumes.
- **In my first lrs launch I killed a running lrs process** to restart with two lock-safe workers. The one output this could have
  hit (c1) was checked and is complete (Volume and Totals lines present).
- **The lead's commits swept in subagents' work in progress** (I ran `git add review4` while they were running). Their final
  versions were committed afterwards, and __pycache__ files were untracked again.
- **Two outputs of mine use producer-format facts:** the type list and r2 values come from k12_holes.json (as the spec intends), and
  my checks never assume the counts; they are recomputed.
- **The verify14 REPORT/logs were not read**, and the producer's own claims in r12/REPORT.md were not used; I saw only the grep
  lines listed above.
- **The previous best was checked from repository files only**, as the mission specifies. No web lookup.
- **No literature value for the K12 covering radius is in the repository** (subagent X searched all local refs). The cross-check in
  (1i) was done computationally instead.
