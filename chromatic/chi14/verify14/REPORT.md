# verify14 — independent verifier for chi(R^14) <= 3720087 (report)

Note: the verifier agent (Opus, written from SPEC14.md / FORMATS.md / SPEC.md only) could not write this file itself (the harness blocked
subagent .md writes); the lead transcribed its final report here verbatim in substance on 2026-12-10 ~21:55 PT. Results of the lead's rerun on
the completed data are appended at the end.

## Agent's first full run (before the simplex centre files existed): OVERALL INCOMPLETE (nothing failed)
`logs/full_run.log`, 1899 s, peak memory < 1 GB, 1 process.
- CHECK 0 claim file: PASS.
- CHECK 1 lattice14: PASS (Gram symmetric PD by exact pivots; leading 12x12 block = k12_holes gram; Schur complement exactly
  tau2*[[1,-1/2],[-1/2,1]] with tau2 = 73/20; sub integral, |det sub| = 3720087; c13, c14 recomputed and equal).
- CHECK 2 K12 certificate: NOT RUN for the simplex types (files missing). Done: Gram integral, det 729, min norm 4 (756 vectors);
  252 deep centres (0 points inside, 81 on the sphere r2 = 8/3), 224 shallow (0 inside, 18 on r2 = 2), all 476 cells span R^12;
  volumes by PyNormaliz and by own placing triangulation agree (deep 1894104, shallow 729); all deep centres in K12*; no duplicates
  mod K12; partial volume 477477504 (remaining 1524096 must come from simplex files).
- CHECK 3 diameter bound: PASS. dist(c_l, K12*)^2 = 2351/3600 exactly for all three edges; delta0 = 3156713/3906250; 4000-piece
  partition: Bnd <= ~3.415984, U0 ~ 14.880604 <= U = 149/10; Lw = 77/5 > U; cutoff 61 >= (sqrt Lw + sqrt U)^2 ~ 60.596 (exact checks).
  Same U0 with Rs2 = 52/25.
- CHECK 4 separation: PASS. dcert gram/sub = lattice file's; index 3720087; all 2637 certificates valid; own enumeration: 5274 nonzero
  v in Gamma with v.v < 61 (2637 up to sign), 0 missing.
Method notes (agent): every decision exact (Fractions, int64 with proven bounds, determinants mod 2^31-1 lifted via a Hadamard bound);
float enumeration margin 1e-6, float-Cholesky error bounded by 8.5e-13; second volume method = own beneath-beyond triangulation (3 deep
cells triangulated, the rest mapped by exactly verified affine bijections of |det| 1), PyNormaliz for all; SPEC14's phi outer cases
return A (or B), a safe overestimate, used as written; README.md in records not read (not a spec file).

Negative tests (agent's run, `logs/tests_summary.txt`): 15 of 16 FAIL as required; test 08 (shallow centre removed) was INCOMPLETE
(needs the volume sum; partial sum dropped by exactly 729, no false PASS); test 17 (simplex centre removed) not built then.

Commands run (agent): cat of the three spec files; small python3 -c inspections; dev/t1.py..t6.py; verify14.py with --checks 0,1,3,4,
--checks 2, and full; make_tests.py; run_tests.sh <cases>; wait_simplex.sh and until/pgrep loops. No git, no network, nothing outside verify14/.

## Lead's rerun on the complete data
(see below; appended when finished)

### Lead's rerun on the complete data (2026-12-10 ~21:55-22:20 PT)
Command: `python3 r12/verify14/verify14.py r12/records/chi14/claim14.json` -> `logs/full_run_final.log`: **OVERALL: PASS (1699.5 s)**.
CHECK 2 now complete: simplex_den9 326592 centres and simplex_den15 108864 centres, 0 points strictly inside, 13 points each; 435932
centres pairwise distinct mod K12; sum of normalised volumes = 479001600 = 12! exactly; deep and shallow volumes agree by both methods.
Negative tests (`python3 make_tests.py && ./run_tests.sh` -> `logs/tests_summary_final.txt`): 17 of 17 FAIL as required (test 08 now fails
at 2.8 volume sum; new test 17 'simplex centre removed' fails at 2.8).
