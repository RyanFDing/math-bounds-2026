# chi(R^14) <= 3720087 = 7 * 3^12  (run r12, 2026-12-10/11) — PROVED (computer-assisted, exact); independent verifier OVERALL PASS 2026-12-10 22:20 PT

- Colours: 3720087. Previous best: 4251528 = 8 * 3^12 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, 2026-11-25, unrefereed;
  construction not read here: zenodo.org is blocked in this session). Before that 3^14 = 4782969. Change: -531441 (-12.5%) vs 4251528, -22.2% vs 3^14.
- Construction: L14 = K12 x {0} + Z (c, tau) + Z (w c, w tau): an omega-equivariantly sheared Eisenstein (A2) layer of side tau over the
  Coxeter-Todd lattice K12 (Z[w]-module, min norm 4); Gamma14 = 3 K12 + (3 + w) * layer (index 3^12 * 7). c (12 rationals, denominator 120
  in K12 coordinates) and tau^2 = 73/20 found by CMA-ES (r12/cmaW*.py) and rationalised (r12/make14.py).
- Proof chain (SPEC14.md): colouring lemma (prestige-geo/chrom/SPEC.md) + strip lemma (same file) + two-layer lemma using the exact Delaunay
  structure of K12 (deep holes r^2 = 8/3, all in K12*; every other hole r^2 <= 52/25; certified by an exact Delaunay-cell list whose normalised
  volumes sum to 12!) => diam(V)^2 <= U0 = 14.8806 <= U = 149/10; exact dual certificates (dcert14.json, 2637 vectors, Lw = 77/5) => min D^2 >= 77/5.
  Horizontal vectors 3u (u minimal in K12) have D^2 = 16 exactly; layer vectors min D^2 = 15.880 (float).
- K12 hole certificate: 252 deep (r^2 8/3) + 224 shallow (r^2 2) + 326592 simplices (r^2 56/27) + 108864 simplices (r^2 52/25) per period;
  normalised volumes 252*1894104 + 224*729 + 326592*3 + 108864*5 = 12! (found by r12/k12walk3.py; checked by the verifier).
- Independent verifier (Opus agent, written from SPEC14.md, FORMATS.md, SPEC.md only): all 5 checks PASS, 17/17 negative tests FAIL as required
  (r12/verify14/REPORT.md, logs/full_run_final.log, logs/tests_summary_final.txt).
- Files: claim14.json, lattice14.json, dcert14.json, k12_holes.json (+ simplex centre files), SPEC14.md.
- Verifier command: python3 r12/verify14/verify14.py r12/records/chi14/claim14.json  (independent, written from SPEC14.md only).
