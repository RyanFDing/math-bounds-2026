# sloanes: Game of Sloanes packings (n unit vectors in C^d, minimise the largest overlap)

Source: branch `cloud-prestige-geo` of the private working repo, commit `99a1e8d7c4afd6b51b6020d7caf74c14433a0152`:
`gos/` is `prestige-geo/gos/` (without `__pycache__/`), `records/gos/` is `prestige-geo/records/gos/`.
The scoring statement for the frame: **6x48, coherence sqrt(7)/6 = 0.440958551844098...**

| Path | What |
|---|---|
| `records/gos/6x48_gauss_exact.txt` | the 6x48 frame, exact Gauss-sum construction (coherence 0.440958551844098 = sqrt(7)/6) |
| `records/gos/6x48_0.440958551845.txt` | the search output for the same packing (0.440958551844578) |
| `records/gos/6x44` to `6x47_*.txt` | the 6x48 packing with 1 to 4 vectors deleted |
| `records/gos/6x49_*.txt`, `6x41_*.txt`, and 3x24, 3x34, 3x48, 6x19, 6x24, 6x39, 7x19, 7x21, 7x29 | other cells that beat the previous best |
| `gos/sotafiles/` | the previous-best packing for each cell, as re-fetched by the run (the comparison baseline) |
| `gos/score.py` | mpmath scorer (50 digits) |
| `gos/indep/gauss48.py` | exact check that the 48 vectors (Fourier vectors over the field with 7 elements plus the standard basis) have squared overlaps in {0, 1/36, 1/6, 7/36} with counts 120, 126, 252, 630, computed in Z[zeta_42] |
| `gos/indep/exactcheck.py`, `gos/indep/results.json` | exact rational checker for all packings against the baselines; `gos/independent_check.md` is its report |
| `gos/search.py`, `derive.py`, `symgen*.py`, `nbr.py`, ... | the search code and run logs |

## Verify
- `python3 -I gos/indep/gauss48.py records/gos/6x48_gauss_exact.txt` ends with `CLAIM VERIFIED` and `FILE AGREES (<1e-30)`.
- `python3 -I gos/indep/exactcheck.py records/gos gos/sotafiles /tmp/ec.json` prints 18 lines, each with `cert=True` (ours + 1e-8 < previous best, exact) and full rank.
- `python3 -I -W ignore gos/score.py 6 48 records/gos/6x48_0.440958551845.txt` prints `0.440958551844578`. (`-W ignore` hides harmless numpy matmul warnings seen on macOS.)
File format: all real parts of all vectors (vector by vector), then all imaginary parts; 2*d*n numbers.

## Discrepancy inside the source files (flagged)
`gos/records/README.md` (written 2026-12-05) lists older previous-best values for three cells (6x47 0.459008, 6x49 0.465679, 6x41 0.429327). A later re-fetch (`gos/sota2/sota_all.tsv`, `gos/sotafiles/`, used by the exact checker) found stronger previous values (0.458531, 0.465664, 0.429286). The top-level table uses the later values, which are the ones the exact checker certifies against; the 5 Dec numbers are kept in the unchanged source README.
