# review2 REPORT (run review2: adversarial review of chi(R^10) <= 21609)

## FINAL status 2026-12-09 03:15 PT (run ended early: done)
**Verdict: HOLDS.** chi(R^10) <= 21609 is correct. Full review: `REVIEW.md`. Corrected spec: `SPEC_fixed.md`.
- Completeness of the 12,210,822-vertex list, the step named as weakest, is now established by three methods that share no code:
  - the producers' PPL BFS, rerun and reproduced byte for byte (sha256 9b2f1816…bd with W=4);
  - my Delaunay-tiling enumeration with the exact volume identity (Σ 10!·vol = 10!), every one of 176,746 cells rechecked exactly by an Opus agent;
  - lrs reverse search (vertices = 12210822, rays = 0).
  All three give the identical sorted set (sha256 711ca235…). R^2 = 157285879/91411200 is exact, and H is exactly the set of Voronoi-relevant vectors.
- Separation was rechecked with independent code: 189 vectors, min D^2 = 7 > Lw = 6.95 > U = 6.9 >= 4R^2.
- Issues, none fatal:
  - SOTA framing: the Decomposition.ai bound of 31213 is still unverifiable, so the gain is -52.6% vs 45619 or -30.8% vs 31213.
  - The README calls the closure check "independent", but it uses the producers' own method.
  - Producer BFS resume bug, with no single-instance lock (did not affect this result).
  - SPEC.md describes only the 28812 route; fixed in SPEC_fixed.md.
- Bonus: the Delaunay tool also reproduces the L9 list of the 28812 claim exactly (1,031,456 vertices, volume identity 9!).
- **PLATEAUED.** This line is finished. Every step of the proof has been checked at least twice, independently, with exact arithmetic. More time cannot add confidence that matters. What is left is outside this machine: reading the Decomposition.ai report (network blocked), reading arXiv 2610.12301 first-hand, and a human-written paper proof or formalisation.

## Status 2026-12-08 23:58 PT
Verdict: HOLDS (draft `REVIEW.md` written; only the lrs row is still open).
- W=4 rerun of the producer BFS reproduces the claimed file byte for byte (sha256 9b2f1816…bd); its set = my Delaunay set.
- Opus agent rechecked all 176,746 Delaunay cells of my enumeration exactly: 0 bad; volume identity holds with its own volumes.
- Codecheck final: no defect that loses a vertex; medium issues: method-shared completeness check (moot now), producer resume bug (did not affect the list).
- lrs: ~6.8M of 12.2M vertices after 3.5 h; continuing.

## Status 2026-12-08 22:55 PT
Verdict so far: HOLDS on every check finished. The weakest step, completeness of the 12.2M-vertex list, is now confirmed by a method independent of the producers' (no PPL, no H, no BFS).
- Own Delaunay-tiling enumeration of L10 (`delaunay/deltile.py`, 6420 s on 2 cores): 176,746 orbits under ±w^k (order 6), i.e. 1,060,476 Delaunay cell classes mod L10; volume identity Σ 10!·vol = 3,628,800 = 10! exactly; 12,210,822 Vor(0) vertices; exact max r^2 = 157285879/91411200 (102 vertices). Sorted canonical vertex set identical to the producer BFS rerun (sha256 711ca235…). Calibrated on E8 and on L9 of the 28812 claim (identical 1,031,456 vertices).
- Producer BFS rerun (Sonnet agent): DONE 12,210,822, R2 = 157285879/91411200 (same as claimed). sha256 vs. the claimed file: pending in rerun/RERUN.md.
- Codecheck (Opus agent, draft): no defect; separation PASS with own code (189 vectors, min D^2 = 7); found a producer resume bug (did not affect the final list) and common-mode PPL use in producer/checker (now moot given the Delaunay check).
- lrs global enumeration still running (~3.9M of 12.2M vertices after 2 h).

## Status 2026-12-08 20:35 PT (start 20:22 PT)
Verdict so far: none yet — checks running.
- Running: (1) my own Delaunay-tiling enumeration of L10 mod translations (`delaunay/deltile.py`; never uses the facet list H or producer code; completeness by flip closure + exact volume identity), calibrated on E8 (19440 Vor vertices, volume identity exact, vertex set identical to the producers' E8 file) — L9 calibration and L10 run in progress; (2) lrs global reverse search on the 1614 inequalities (`lrs/`); (3) Sonnet agent: rerun of the producer BFS + verify_direct (`rerun/`); (4) Opus agent: adversarial code review + own separation check (`codecheck/`).
- Done: SOTA recheck (Sonnet agent, `sota/SOTA2.md`): ivaleo/Chromatic HEAD unchanged 68ea930 (2026-09-16), lists 21609 as "candidate without a trusted certificate"; best verifiable proven bound 45619; the cited Decomposition.ai 31213 still unverifiable (site not reachable). Draft `SPEC_fixed.md`.
