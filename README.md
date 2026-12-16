# Improved bounds on four math problems, found by AI search and checked by machine

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25033718.svg)](https://doi.org/10.5281/zenodo.25033718)

Author: Ryan Ding. Cite: DOI 10.5281/zenodo.25033718 (all versions). Contact: open a GitHub issue on this repository. Plain-English summary: [SUMMARY.md](SUMMARY.md).

Four problems, each with a stored certificate that a short program (or the Lean kernel) checks:
1. **Van der Waerden numbers W(r,3)**: longest run 1..n that can be coloured with r colours with no three equally spaced numbers of one colour. Larger n is better.
2. **Chromatic number of R^n (n = 10, 11, 14)**: colours needed so that no two points at distance 1 share a colour. Smaller is better. Computer-assisted proof.
3. **Game of Sloanes**: n unit vectors in complex 6-space with the smallest possible largest overlap (coherence). Smaller is better.
4. **Covering designs C(v,k,t)**: fewest k-subsets of {1..v} covering every t-subset. Smaller is better. See the section below the results table.

## Results

| Problem | Previous best (source) | Ours | % change | How verified |
|---|---|---|---|---|
| W(11,3) > n | 1298 (A. Lodha, Zenodo 10.5281/zenodo.25082920, 2026-12-11); IRSI lists 1292 (irsi.ai/tables.html) | 1217 | below best known | 3 exact checkers; Lean kernel; outside checks (see below) |
| W(14,3) > n | 2717 (S. Schubr, Zenodo 10.5281/zenodo.25103543; first posted 2026-12-03) | 2717 | ties best known | 3 exact checkers; Lean kernel; outside checks |
| W(15,3) > n | 4090 (A. Lodha, Zenodo 10.5281/zenodo.25082920, posted hours before ours) | **4091** | **best known, +1** | 3 exact checkers; Lean kernel; outside checks |
| W(16,3) > n | 4137 (A. Lodha, Zenodo 10.5281/zenodo.25082920) | **4156** (2026-12-13) | **record, +19** | 3 exact checkers + an independent brute force (no Lean file yet); earlier 4113 is in Lean |
| W(17,3) > n | 4271 (A. Lodha, same record) | **4282** (2026-12-13) | **record, +11** | 3 exact checkers + an independent brute force (no Lean file yet) |
| W(23,3) > n | 12275 (S. Schubr, Zenodo 10.5281/zenodo.25103543) | **12291** (2026-12-13, found directly) | **record, +16** | 3 exact checkers + an independent brute force (no Lean file) |
| W(24,3) > n | 12411, implied by A. Lodha's W(16,3) > 4137 via the product rule (stated in S. Schubr v11) | **12468** = 3 x 4156 (product of our new 16-colouring) | **record, +57** | 3 exact checkers + an independent brute force (no Lean file) |
| chi(R^10) <= | 31213 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24524903, 2026-11-25, unrefereed); 45619 before that (Ivanov-Glushkova, arXiv 2609.20436) | **21609** | -30.8% vs 31213 (-52.6% vs 45619) | exact rational certificates; independent verifier; 12.2M-vertex list checked by adjacency closure (the list itself is not in this repo, see chromatic/) |
| chi(R^10) <= | same | **28812** | -7.7% vs 31213 (-36.8% vs 45619) | exact rational certificates; independent verifier; lrs enumeration; adversarial review (reviews/review) |
| chi(R^11) <= | 137781 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, unrefereed) | **115248** | -16.4% vs 137781 | exact checker (chromatic/chrom/verify3) passes; AI-run adversarial review HOLDS (reviews/review3: own BFS + mplrs, identical 11,416,296-vertex sets); checked by AI agents only, no human review yet; builds on the 28812 lattice |
| chi(R^14) <= | 4251528 = 8 * 3^12 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, unrefereed; cited, record not fetched) | **3720087 = 7 * 3^12** | -12.5% vs 4251528 | exact rational certificates; independent verifier (chromatic/chi14/verify14, 5 checks PASS, 17/17 negative tests rejected); AI-run adversarial review HOLDS (reviews/review4: own code, K12 hole structure proved 3 ways); exact bound diam(V)^2 <= 53569/3600 < 149/10; checked by AI agents only, no human review yet |
| Sloanes 6x48 coherence | 0.462049526402 (loopstudioapp/science results/004; board 0.462538661) | **0.440958551844 = sqrt(7)/6** | -4.56% | exact arithmetic in Z[zeta_42]; exact rational checker |
| Sloanes 6x47 | 0.458531347065 (PR 24 of the official repository) | 0.440958551844 | -3.83% | same packing with vectors deleted; exact checker |
| Sloanes 6x46 | 0.455407585619 (loopstudioapp/science) | 0.440958551844 | -3.17% | same |
| Sloanes 6x45 | 0.450349808502 (loopstudioapp/science) | 0.440958551844 | -2.09% | same |
| Sloanes 6x44 | 0.445897110673 (PR 17) | 0.440958551844 | -1.11% | same |
| Sloanes 6x49 | 0.465664413558 (PR 24) | 0.462836072782 | -0.61% | exact checker |
| Sloanes 6x41 | 0.429285690511 (PR 29) | 0.428957372233 | -0.08% | exact checker |

Nine more Game of Sloanes cells (3x24, 3x34, 3x48, 6x19, 6x24, 6x39, 7x19, 7x21, 7x29) are in `sloanes/records/gos/`, with margins in `sloanes/gos/independent_check.md`.

**New W(r,3) records, 2026-12-13.** A full-sequence local search with weighted progressions (code and run log: `vdw/code/vdw16/`) found W(16,3) > 4156, W(17,3) > 4282 and W(23,3) > 12291; the product rule then gives W(24,3) > 12468. Best known values were re-read on 2026-12-13 (Zenodo records of Lodha and Schubr, arXiv:2611.41715v2, irsi.ai/tables.html). With W(15,3) > 4091, five W(r,3) values here are the best known. The new files have not yet been checked by anyone outside this project.

**W(r,3) correction, 2026-12-12.** An earlier version of this table compared against out-of-date values and called all seven W(r,3) bounds records. Thanks to Edgardo Roldán-Pensado, Miguel Raggi and Tania Garibay, who pointed this out; the table above now uses the best values we know of (read 2026-12-12). Several other groups (Lodha, Schubr, Horton; see arXiv:2611.41715v2) found long W(r,3) colourings in the same weeks. At that time our only W(r,3) record was W(15,3) > 4091 (one more than Lodha's 4090; superseded 2026-12-13, see above). W(24,3) > 12339 is not a record: the same product rule applied to Lodha's 4137 gives 12411 (corrected 2026-12-12, after the first v1.1.1 text).

**Outside verification.** Younes Mouhib checked all 26 colouring files at commit ff75331 (including 11, 14, 15, 16 and 17 colours) with his own verifiers (repository hj-vdw-reproducibility) and found them valid. Roldán-Pensado, Raggi and Garibay checked the five main colourings (r = 11, 14, 15, 16, 17) on 2026-12-10 with two brute-force checkers of their own and found all five valid. These are the first checks by people outside this project; they cover the W(r,3) colourings only.

Notes on the table. Percent = (ours - previous) / previous. "Previous best" is the best value the authors of this repo could find on GitHub or Zenodo on 5-8 December 2026; arXiv was not reachable from the machines that ran the searches, and a newer value may exist. The convention of each cited W(r,3) value (colouring length n for W(r,3) > n) was checked against the witness files on 2026-12-12 (see the correction note above). Nothing here has been submitted to any list, board or journal.

Caveats stated by the underlying reports:
- chi(R^10) <= 21609: the completeness check of the 12,210,822-vertex list compares vertices by 128-bit fingerprints and uses the same polyhedral library (PPL) as the enumeration. The second review (`reviews/review2/REVIEW.md`) is finished, verdict HOLDS: three independent enumerations give the same 12,210,822 vertices. Its Delaunay cell list (176,746 orbits) was regenerated on a clean machine on 2026-12-12 and is published as plain text with its sha256 in `reviews/review2/delaunay_cells/`. <!-- R11-VERTICES (drop if archive not ready) --> The 11,416,296-vertex Voronoi-cell vertex list for chi(R^11) <= 115248 is archived in `chromatic/R11_vertices/` (canonical sha256 74d045c641caee9f3c13ff05b754f82932e7e70fb1e7ce65c6fb64d22ac73686). <!-- /R11-VERTICES --> All reviews so far were run by AI agents; no outside human check yet. 28812 has a finished review (`reviews/review/REVIEW.md`, verdict HOLDS).
- chi(R^10): the lattices proved are rational roundings of the offsets that Ivanov and Glushkova give as floating-point candidates; the construction idea is theirs.
- chi(R^14) <= 3720087: lattice = Coxeter-Todd lattice K12 with an Eisenstein (A2) layer, colour sublattice of index 7 * 3^12. The previous value 4251528 is taken from a citation; its Zenodo record was not fetched by the machines that ran the proof or the review. Spec errata found by review4 (all harmless to the proof): SPEC14 states the max non-deep hole r^2 as 56/27 (it is 52/25); the outer branches of phi in Lemma C are conservative; the exact closed form diam(V)^2 <= 53569/3600 replaces the partition estimate 14.8806.
- Sloanes 6x48: the Gauss-sum construction belongs to a known family of codebooks; what is new is that this member beats every value found on the public board for this cell. A literature search for an earlier 48-vector packing with coherence sqrt(7)/6 was not completed.


## Covering designs (smaller is better)

C(v,k,t): fewest k-subsets of {1..v} such that every t-subset lies in at least one. Previous best = the live entry on coveringrepository.com (formerly the La Jolla Covering Repository), read 2026-12-11. These are not on that site: listing there needs its subscriber-only Windows validator. Found by removing one block from the published cover, repairing, and repeating. Checked by `coverings/verify_cover.py` (distinct blocks, block size, point range, every t-subset covered).

| Instance | Previous best (live, dated) | Ours | File |
|---|---|---|---|
| C(36,16,5) | 182 (14/05/2024) | **178** | `coverings/records/C_36_16_5_b178.txt` |
| C(40,12,3) | 66 (16/02/2026) | **65** | `coverings/records/C_40_12_3_b65.txt` |
| C(42,21,5) | 87 (28/02/2026) | **86** | `coverings/records/C_42_21_5_b86.txt` |
| C(72,10,3) | 561 (23/12/2025) | **560** | `coverings/records/C_72_10_3_b560.txt` |
| C(80,24,3) | 66 (20/02/2026; listed as a multiple of the (40,12,3) cover) | **65** (found by shrinking the 66-block cover directly; also follows by doubling our C(40,12,3)) | `coverings/records/C_80_24_3_b65.txt` |
| C(84,25,3) | 66 (16/02/2026) | **65** | `coverings/records/C_84_25_3_b65.txt` |
| C(96,22,3) | 134 (25/08/2025) | **132** | `coverings/records/C_96_22_3_b132.txt` |
| C(97,22,3) | 140 (25/08/2025) | **139** | `coverings/records/C_97_22_3_b139.txt` |
| C(99,21,3) | 156 (05/03/2025) | **155** | `coverings/records/C_99_21_3_b155.txt` |
| C(99,23,3) | 131 (07/03/2025) | **130** | `coverings/records/C_99_23_3_b130.txt` |
## How to verify

Everything light, in one command (about 30 s, first `python3 -m venv .venv && .venv/bin/pip install -r requirements.txt`, then `PY=.venv/bin/python ./verify_all.sh`; Lean optional). Output from the staging run: `VERIFY_LOG.txt`. A clean cloud machine (fresh venv, 2026-12-12) gave 26 PASS, 0 FAIL, 2 SKIP: `reviews/review2/delaunay_cells/verify_all.log`.

One line per result (run from the repository root):

| Result | Command |
|---|---|
| W(11,3) > 1217 | `python3 -I vdw/verify/vdw_verify.py vdw/records/W_11_3_n1217.txt` |
| W(14,3) > 2717 | `python3 -I vdw/verify/vdw_verify.py vdw/records/W_14_3_n2717.txt` |
| W(15,3) > 4091 | `python3 -I vdw/verify/vdw_verify.py vdw/records/W_15_3_n4091.txt` |
| W(16,3) > 4113 | `python3 -I vdw/verify/vdw_verify.py vdw/records/W_16_3_n4113.txt` |
| W(17,3) > 4222 | `python3 -I vdw/verify/vdw_verify.py vdw/records/W_17_3_n4222.txt` |
| W(23,3) > 12273, W(24,3) > 12339 | `python3 -I vdw/verify/vdw_verify.py vdw/products/W_23_3_n12273_prod15.txt` and `.../W_24_3_n12339_prod16.txt` |
| Each vdW file, second and third checker | `python3 -I vdw/verify/vdw_verify_indep.py FILE` and `python3 -I vdw/verify/vdw_check.py FILE` |
| All five main vdW files in Lean | `cd lean && lake build` (Lean 4.24.0, core only, about 80 s; not run in the staging copy, no toolchain installed) |
| chi(R^10) <= 28812 | `mkdir -p /tmp/c/prestige-geo && cp -R chromatic/chrom /tmp/c/prestige-geo/chrom && sed "s\|/home/user/idea-loop/prestige-geo/chrom\|/tmp/c/prestige-geo/chrom\|" chromatic/chrom/verify2/verify_all.py > /tmp/c/va.py && python3 -I /tmp/c/va.py` (prints `allok True`; check E, the PPL comparison, was never run; the script rewrites verify2/REPORT.md, hence the copy) |
| chi(R^10) <= 21609, separation part | `cp reviews/review2/codecheck/sep_check.py /tmp/c/ && (cd /tmp/c && python3 -I sep_check.py)` (run after the 28812 command above, which creates /tmp/c/prestige-geo/chrom; needs python-flint) |
| chi(R^10) <= 21609, full vertex list (heavy) | see `chromatic/README.md` (47 min on 4 cores, 1 GB file); not part of `verify_all.sh` |
| chi(R^14) <= 3720087 (heavy) | `python3 -I chromatic/chi14/verify14/verify14.py chromatic/chi14/claim14.json` (about 30 min, < 1 GB; needs numpy, python-flint, PyNormaliz); not part of `verify_all.sh` |
| Sloanes 6x48 = sqrt(7)/6, exact | `python3 -I sloanes/gos/indep/gauss48.py sloanes/records/gos/6x48_gauss_exact.txt` |
| Sloanes, all 18 files, exact rational test | `python3 -I sloanes/gos/indep/exactcheck.py sloanes/records/gos sloanes/gos/sotafiles /tmp/ec.json` |
| Covering designs, all 10 | `for f in coverings/records/C_*.txt; do python3 -I coverings/verify_cover.py $f $(basename $f .txt \| tr '_b' '  ' \| cut -d' ' -f2-); done` |
| Sloanes 6x48, mpmath scorer | `python3 -I -W ignore sloanes/gos/score.py 6 48 sloanes/records/gos/6x48_0.440958551845.txt` |

## Folder map

| Folder | Contents |
|---|---|
| `vdw/` | colourings (`records/`, `products/`), previous-best witnesses (`previous/`), three checkers (`verify/`), construction scripts (`code/`), `REPORT_focus.md` |
| `lean/` | Lean 4 proofs of the five main colourings |
| `chromatic/` | chi(R^10) and chi(R^11) lattices (`chrom/`), chi(R^14) record and verifier (`chi14/`), polytope data, dual certificates, verifiers, specification (`chrom/SPEC.md`) |
| `sloanes/` | Game of Sloanes packings, scorers, exact checkers, previous-best files |
| `coverings/` | 10 covering designs below the live records (`records/`), checker `verify_cover.py`, negative test (`tests/`) |
| `reviews/` | four AI-run adversarial review reports with their code and logs |
| `SUMMARY.md` | plain-English summary of the whole work (paper draft summary, from branch cloud-paper) |
| `verify_all.sh`, `VERIFY_LOG.txt` | every light check, and its recorded output |

Each folder has a README with the source branch and commit. Files were copied unchanged from the private working repository, with these exceptions: Python bytecode caches (`__pycache__`) are left out, and one personal name was removed from `vdw/REPORT_focus.md` (the only edited file). Paths written inside copied reports follow the working repository's layout (`prestige-geo/chrom/`, `prestige-combo/records/`), which maps to `chromatic/chrom/` and `vdw/records/` here.

## AI use

The search, the code, the certificates and the proofs in this repository were produced by AI agents (Anthropic Claude models) running as autonomous coding agents, directed by the author. The author set the goals, chose which targets to pursue and set the rules. Every claim is backed by a machine-checkable certificate: a colouring file, a lattice with exact rational certificates, or a packing file, each checked by programs written separately from the search code, and for the vdW colourings also by the Lean kernel. The rules the agents worked under: a script, not an agent, decides validity; a result counts only after two independently written exact checkers accept it; the strongest claims go to a separate agent told to break them. Failed attempts are logged in the reports. The human author remains responsible for the claims.

## License

Code: MIT (`LICENSE`). Data and certificates: CC-BY-4.0 (`LICENSE-data`).
