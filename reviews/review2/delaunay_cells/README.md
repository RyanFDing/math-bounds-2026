# Delaunay cell list for the chi(R^10) <= 21609 lattice

The complete list of Delaunay cells of the lattice in `chromatic/chrom/lattice_21609.json`, up to its symmetry group of order 6. It is the certificate behind the covering-radius part of chi(R^10) <= 21609 (review2).

- `delaunay_L10_cells.txt.xz`: plain text, one tab-separated line per orbit representative, sorted by canonical key, all values exact integers or rationals. 176,746 orbits, 1,060,476 classes mod L, sum of orbit size x 10!·volume = 3,628,800 = 10!, max r^2 = 157285879/91411200.
- `SHA256SUMS`: sha256 of the text file (`dda5473c...`) and of the .xz (`a802a770...`). Check with `xz -dc delaunay_L10_cells.txt.xz | sha256sum`.
- `read_cells.py`: an independent reader. Run `python3 read_cells.py delaunay_L10_cells.txt.xz chromatic/chrom/lattice_21609.json` (from the repo root, with paths adjusted; about 8 min). It recomputes the keys and orbit sizes from the group, the counts and the volume sum, and checks that every cell's points are equidistant from its centre (exact Fractions). Expected output: `read_cells_output.txt`.
- `export_cells.py`: how the text was written from deltile.py's output.

Provenance: regenerated on 2026-12-12 on a clean cloud machine (4 cores) with `reviews/review2/delaunay/deltile.py <lattice> OUT 4 36/5 W_21609.json` (3184 s). The output matched review2's `summary_L10.json` in every field. The full exact recheck of all 176,746 representatives (empty sphere, own placing volume) found 0 bad cells (`full_summary.log`). The same machine ran `verify_all.sh` (`verify_all.log`: 26 PASS, 0 FAIL, 2 SKIP for Lean and the 1 GB vertex list) and `chromatic/chi14/verify14/verify14.py` (`verify14.log`: OVERALL PASS). These checks were run by an AI agent, not yet by an outside person.

Extra packages, not in requirements.txt: deltile.py needs `pplpy`; verify14.py needs `numba` and `PyNormaliz`.
