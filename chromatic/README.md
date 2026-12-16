# chromatic: chi(R^10) <= 21609 and <= 28812 (computer-assisted)

Source: branch `cloud-prestige-geo` of the private working repo, commit `99a1e8d7c4afd6b51b6020d7caf74c14433a0152`.
`chrom/` is `prestige-geo/chrom/` with `__pycache__/` removed; `records_chrom_README.md` is `prestige-geo/records/chrom/README.md` (the run's own statement of each proof, unchanged).

| Path | What |
|---|---|
| `chrom/SPEC.md`, `chrom/FORMATS.md` | the mathematics (colouring lemma, strip lemma) and the file formats. Read SPEC.md first (42 lines). |
| `chrom/lattice_21609.json`, `chrom/lattice_28812.json`, `chrom/W_isometry.json` | exact lattices (Gram matrices, sublattices, index) |
| `chrom/dcert/dcert_21609.json`, `dcert_28812.json` | exact dual certificates: 189 vectors for 21609, 165 for 28812 |
| `chrom/covrad/outL9/` | L9 polytope vertices (1,031,456, xz) and covering radius, used by the 28812 proof |
| `chrom/covrad/outL10_21609/` | facet list, covering-radius claim R^2 = 157285879/91411200, logs of the breadth-first vertex enumeration and of the completeness check. `PIPE_FAIL` is a leftover marker from a failed Normaliz pipe (the final list came from the BFS). |
| `chrom/verify/` | enumeration and adjacency-closure code and logs |
| `chrom/verify2/` | independent verifier written from SPEC/FORMATS (`verify_all.py` for 28812, `verify_direct.py` and `complete_check2.py` for 21609) |
| `chrom/build.py`, `chrom/dcert/make_dcert.py`, `chrom/covrad/covrad.py` | producer code |
| `chrom/d11/`, `chrom/verify3/` | chi(R^11) <= 115248 and its exact verifier. The checker passes and an AI-run adversarial review (`../reviews/review3/`) holds; no human review yet. |

<!-- R11-VERTICES (drop if archive not ready) -->
The chi(R^11) vertex list (11,416,296 vertices, canonical sha256 `74d045c641caee9f3c13ff05b754f82932e7e70fb1e7ce65c6fb64d22ac73686`) is archived in `R11_vertices/`.
<!-- /R11-VERTICES -->

## What is proved, in four lines
1. Colouring lemma: if diam(Vor(L)) < min over nonzero v in G of dist(V, V+v), then chi(R^10) <= [L:G].
2. 21609: R(L10)^2 = 157285879/91411200 exactly, from a list of 12,210,822 polytope vertices found by exact breadth-first search; hence diam^2 <= 69/10 (= U). Then 189 exact dual certificates give D(v)^2 >= 7 > Lw = 139/20 > U for every short v in G10, and 28 >= (sqrt Lw + sqrt U)^2 covers the rest.
3. 28812: the strip lemma reduces to the 9-dimensional lattice L9, R(L9)^2 = 32730481/20793600 from 1,031,456 vertices; 165 certificates.
4. The lattices are rational roundings of Ivanov and Glushkova's floating-point candidates (github.com/ivaleo/Chromatic); the construction is theirs, the exact proofs are ours.

## Verify
- 28812 (about 20 s): `mkdir -p /tmp/c/prestige-geo && cp -R chrom /tmp/c/prestige-geo/chrom && sed "s|/home/user/idea-loop/prestige-geo/chrom|/tmp/c/prestige-geo/chrom|" chrom/verify2/verify_all.py > /tmp/c/va.py && python3 -I /tmp/c/va.py` prints `allok True` (checks A to D pass; check E, a PPL comparison, was never run and prints FAIL, see `../reviews/review/REVIEW.md` issue 2). The sed is needed because the script has a hard-coded path; the copy is needed because the script rewrites `verify2/REPORT.md`.
- 21609 separation part (2 s, needs python-flint): see the command in the top-level README, or run `../verify_all.sh`.
- 21609 full vertex list (heavy, not run in staging). The 12,210,822-vertex file is 1.0 GB and is not in the repository (sha256 `9b2f1816cad827d6346b3b9de69136cd845b72f72eaf7e3ceb836dd39a07c2bd`). Regenerate with `python3 chrom/verify/bfs_vertices.py chrom/covrad/outL10_21609/L10_21609.facets.json OUT 4` (47 min on 4 cores per the source report; needs PPL bindings), then check with `python3 chrom/verify2/verify_direct.py chrom/lattice_21609.json chrom/covrad/outL10_21609/L10_21609.covrad.json OUT/vertices.txt chrom/dcert/dcert_21609.json` and `chrom/verify2/complete_check2.py`. Do not run this on a 16 GB laptop alongside other jobs.

## Caveats
See the top-level README. In short: the 21609 completeness check uses 128-bit fingerprints and the same library as the producer; its AI-run adversarial review is finished, verdict HOLDS (`../reviews/review2/`), as are those of 28812, 11 and 14; no human has reviewed any of them yet. The source README names a Normaliz out-of-memory failure on the 21609 cell (14 GB) and says no human-written paper proof and no formalisation exist yet.
