# review3 REPORT (run review3, adversarial recheck of chi(R^11) <= 115248; branch cloud-review3 from origin/cloud-prestige-geo @ 244be32)

## Status 2026-12-10 16:25 PT (FINAL) — verdict: HOLDS
- chi(R^11) <= 115248 holds. Full review: `REVIEW.md`. No mathematical or computational defect found; issues are documentation and provenance only
  (the previous best 137781 can be confirmed only as cited in repo files; the vertex-file hash is of an unsorted file).
- 10-dim base: my own exact BFS (C6 quotient, own DD) and mplrs (lrslib 0.71b, vertices=11416296 rays=0, 12785 s) give IDENTICAL
  11,416,296-vertex sets (sha256 of the sorted int64 [D,C] set 74d045c6...); exact max x^T G x = 24660631/15595200 at 306 vertices = claim.
- Lemma: proof written out and inputs checked exactly (`lemma/`). Separation: 253 pairs, all certificates valid, min D^2 = 7 (`sep/`).
  Index |det sub| = 115248.

## Status 2026-12-10 13:45 PT — verdict so far: HOLDS (pending the lrs cross-check, running)
- Step 1 (10-dim base): OWN exact BFS on the vertex graph of P modulo C6 = <W, -I> (`closure/own_bfs.py`, own exact DD for the
  tangent cones `closure/dd.py`, exact endpoint certificates; no producer/verify code): 1,902,716 orbits, all of size 6 =>
  **11,416,296 vertices**, all in P exactly; 0 fallbacks, 0 non-vertices; exact max x^T G x = **24660631/15595200**, attained at 51
  orbits = 306 vertices; 20,792,028 edges from the orbit reps (x 6 = 124,752,168 directed edges = the producer's count). 2011 s on 2
  cores. DD checked against brute force on 49/49 real tangent cones (10..14 tight rows) and on random cones. Completeness: graph of a
  polytope is connected (Balinski) and C6 acts by graph automorphisms. sha256 of my sorted int64 set 74d045c6...
- Independent global check still running: mplrs (lrslib 0.71b built from the Ubuntu source, OpenMPI) on the uncut 1626-row
  H-representation, ~2.4M of 11.4M vertices so far; ETA ~16:10 PT; its set will be compared exactly with the BFS set.
- Step 2 (lamination lemma): proof written out in `lemma/LEMMA.md`; exact inputs checked (`lemma/lemma_check.log`): leading block = G10,
  c = file c_L10coords, t2 = 19/40 > 0, Gram of the laminated basis reproduces G11; U11 = 26512561/3898800 <= 69/10.
- Steps 3/4 (Opus subagent, own code, `sep/SEP.md`): PASS. 506 vectors = 253 pairs with v.v < 28 by 4 independent exact counts;
  all 253 certificates valid; min certified D^2 = 7 exactly (120 horizontal vectors, tight); |det sub| = 115248 = 4 * 28812.
- Deviation: an initial attempt with lrs on 3 sector pieces was abandoned (cut planes created ~99.6% artificial vertices).

## Status 2026-12-10 12:45 PT — verdict so far: UNRESOLVED (work started)
- Setup: branch cloud-review3, folder review3/. Mission: origin/main missions/review3.md.
- Step 1 (10-dim base, completeness of the 11,416,296-vertex list): the vertex file is not in git (gitignored, 948 MB), so it is
  recomputed from scratch. Own lrs input (lattice coordinates, exact rationals; `lrs/mkine.py`), split into 3 pieces that cover a
  fundamental sector of C6 = <W, -I> (W from chrom/W_isometry.json; checked here exactly: W^T G W = G, W^2+W+I = 0, W permutes the
  1626 facet vectors, H closed under -1; `lrs/mksector.py`). lrs 7.1 (GMP) running on the 3 pieces.
- Step 3/4 (separation, cutoff-28 enumeration, 253 certificates, index): delegated to an Opus subagent (effort high) writing its own
  exact code without access to producer/verify3 code; output will be review3/sep/SEP.md.
- Step 2 (1-dim lamination lemma): lead, in progress.
