# Review of the claim chi(R^10) <= 28812 (prestige-geo, branch cloud-prestige-geo @ 2837643)

Run review, 2026-12-07/08. I started from the assumption that the claim is wrong and tried to break it.

## Verdict: HOLDS (mathematics and computation). The SOTA framing has a gap.

- **The bound holds.** I found no error in the proof chain. I re-derived every lemma in `chrom/SPEC.md` and redid every exact check with my own code. The one step that rests on a big computation is that the list of 1,031,456 polytope vertices for L9 is complete. It has now been confirmed three ways with different code (details in the "What was checked" table):
  - the producer's PPL-based adjacency closure, which I reran;
  - my own adjacency closure, which does not use PPL;
  - an independent global vertex enumeration with lrs (`review/indep/INDEP.md`: lrs reverse search, exact, 1,031,456 vertices, 0 rays, vertex set identical to the producers' list).
- Searches for points far from the lattice did not break any bound (see the table). In L9 the furthest point found is at exactly the claimed squared covering radius. In L10 it is well below the strip-lemma bound.
- **The SOTA framing is not established.** "Previous proven bound 45619" is correct for Ivanov-Glushkova's repository and arXiv 2609.20436. However, a third-party paper dated 2026-11-29 cites "Decomposition.ai, November 2026" for a "rational-verified" chi(R^10) <= 31213 = 13*7^4. I could not check this source from here. If that bound is right, 28812 is still the best known bound, but the gain is -2401 (-7.7%), not -16807 (-36.8%).

## Issues, ranked by severity

| # | severity | where | issue |
|---|---|---|---|
| 1 | **medium (claim framing)** | `prestige-geo/records/chrom/README.md:3,6`; `chrom/SPEC.md:42` | **Previous SOTA may not be 45619.** `joacibb/hadwiger-nelson-leech-R26-R30` (commit 4531b089, 2026-11-29), `paper.tex:73`, cites [DecompositionAI2026] (`paper.tex:476-478`, "Explicit rational-verified upper bounds ..., November 2026") for chi(R^10) <= 31,213 = 13*7^4. It cites the same source for chi(R^11) <= 137781, which beats the open T2 target of 144060. The site is blocked from here and one web search found nothing more. The README must not say "-36.8%" or "previous proven bound 45619" until this is resolved. No source found lists a proven bound <= 28812 for n = 10. Details: `review/sota/SOTA.md`. |
| 2 | low-medium (documentation vs proof) | `chrom/SPEC.md:31-33`; `chrom/verify2/REPORT.md:19,27`; `records/chrom/README.md:11-20` | **SPEC requires something that was never done.** SPEC.md:33 says the Normaliz and PPL vertex sets "must agree", but the PPL global run never finished, and verify2/REPORT.md still shows check E as FAIL. The record actually relies on a different argument, adjacency closure (README step 3). That argument is sound: every listed point is a vertex (B4), the polytope is bounded (no edge is unbounded), every edge ends at a listed vertex, and the vertex graph of a polytope is connected (Balinski). But SPEC.md never states it. SPEC.md should be rewritten to name adjacency closure (with Balinski) as the completeness proof, cite the lrs agreement, and drop the PPL requirement. The lrs run (review/indep) now supplies an independent global enumeration that agrees exactly. |
| 3 | low (code robustness; not a false pass) | `chrom/verify/adjacency_closure.py:37,54` | **Possible int64 overflow.** The assert bounds GH and HH, but not the ray coefficients d, and `GH @ d` is computed in int64. An overflow could only make the check report missing neighbours that are not missing. It cannot make a missing vertex look present, because a wrong step lands outside P, and every listed point is verified to lie in P. My reimplementation switches to Python integers when needed, and its edge count matches exactly, so no overflow happened. |
| 4 | low (unproved remark, unused) | `chrom/SPEC.md:17` | "kernel(pi) ∩ L10 = K" is stated without proof. It is true trivially, because b1..b10 is a basis and K = span_Z(b1..b8). The strip lemma does not use it. |
| 5 | low (wording) | `records/chrom/README.md:4-5`; `chrom/lattice_28812.json` notes | **The proved lattice is not Ivanov-Glushkova's.** The repository gives its offset only as floats. Here it is rounded to the nearest 1/24 in each E8-basis coordinate, which moves the offset by about 0.061, so this is a different nearby lattice (review/sota/SOTA.md §2). The README says "rationalised", which is accurate. Their float values (diam 2.53595, d = 1.0433) do not transfer; the exact proof covers only this lattice, which is all it needs. "The construction is theirs" is fair credit for the design. |
| 6 | low (thin margin, but exact) | `chrom/dcert/dcert_28812.json` | **The margin is small but exact.** Lw - U = 33/5 - 34294333/5198400 = 0.0029; in terms of R(L9)^2 it is 0.00073. Every comparison is exact rational arithmetic, so the margin carries no numerical risk. The strip bound itself is loose: R(L10)^2 found ~1.5813 against the bound 1.6493. |
| 7 | low (sources) | `records/chrom/README.md:6` | **Lower bound 729 not read first-hand.** "729 (Davies 2026)" is confirmed only from secondary GitHub sources: the leaps-in-bounds CSV, and a quote of arXiv 2610.12301 Table 1. arXiv is blocked here. |
| 8 | info | `chrom/covrad/outL9/lattice_L9.covrad.json` "statement" | **"Exact covering radius" goes beyond the bound.** The word "exact" relies on H being all the Voronoi-relevant vectors. The bound does not need this, because any finite set of lattice vectors gives a polytope P ⊇ Vor(L9). The independent recheck confirms it: H is exactly the set of Voronoi-relevant vectors, so the word "exact" is justified as well (review/indep/INDEP.md task 4). |

## What was checked (and by whom)

| step | check | result |
|---|---|---|
| Colouring lemma (SPEC §1) | Re-derived. Points of one colour are either in the same tile (distance <= diam) or in tiles p, p' with p - p' in G10 \ {0} (distance >= D(p-p')). D(v) = dist(V, V+v) = 2 dist(v/2, V) by central symmetry and convexity. | correct |
| Strip lemma (SPEC §2) | Re-derived step by step: the inradius of an equilateral triangle is s/(2√3); dist(x, A) = dist(pi(x), E) because A ⊇ p + K_R; Pythagoras with y - q in the direction of A. The three edge directions for e = -1 are b9, b10 and b9+b10 (lead L3b). | correct |
| Exact data | `review/lead/lead_check.py`, my own code: L1 Gram PD (Sylvester); L2 index 28812; L3 Schur complement 361/400·[[1,-1/2],[-1/2,1]]; L4 W integer, det 1, W^T G W = G, W(K) = K, W b9 = b10, W b10 = -b9-b10, so the three M_l are isometric; L5 U = 4(R2 + s2/12) = 34294333/5198400, Lw = 33/5 > U, cutoff 27 >= (√Lw+√U)^2 = 26.394 exactly. | all PASS (`review/lead/lead_check.log`) |
| Short vectors of G10 | My own enumeration by a different method (dual-box bound x_i^2 <= 27 (S^-1)_ii over 3.9e8 boxes, exact filter; not Fincke-Pohst): 330 vectors (165 up to sign), min norm 3191/200. All 165 certificates rechecked exactly, each v is in G10, and they cover the enumeration exactly. | PASS; min certified D^2 = 7 |
| Max vertex norm of the L9 list | Recomputed exactly: 1,031,456 vertices, max = 32730481/20793600, reached 152 times. | PASS |
| Reruns | `verify2/verify_all.py` (copy that writes to review/reruns), A-D all PASS, identical numbers; `verify/adjacency_closure.py` on 2 workers, 10,416,756 edges, 0 missing; negative test (1% of vertices dropped) gives 278 missing out of 3000 vertices checked. | match the originals (`review/reruns/RERUNS.md`) |
| **Completeness of the L9 vertex list (weakest step), my new check** | `review/lead/adj_noppl.py`: adjacency closure without PPL or Normaliz. Tangent-cone rays come from my own exact integer double description (simplicial start, combinatorial adjacency test). Uses the ±I symmetry (H = -H and S = -S both checked). Calibrated on E8: 19440 vertices, 0 missing. Negative test: 391 missing. Full run: 515,728 ± representatives, 5,208,378 edges, 130,590 degenerate representatives, **0 missing**. The edge and degenerate counts match the PPL-based run exactly (half of 10,416,756 and of 261,180). | PASS |
| Independent falsification (Opus agent, `review/indep/INDEP.md`) | Own code from the math, no producer code. (1) L9 deep-hole search, 20,000 random starts, exact rational refinement: max = 32730481/20793600 exactly (383 hits), nothing larger; vertex_max checked exactly (19 nearest lattice points); all 6,043 search-derived Voronoi vertices are in the list. (2) L10 deep-hole search, 17,600 starts (cut by the container restart): max exactly verified 24660631/15595200 ~ 1.58130 < strip bound 1.649273; 4R^2 >= 6.325 (a lower bound only). (3) Exact Vor(L10) from its own L10/2L10 classification (1,626 relevant vectors); exact lower bounds give min D(v)^2 = 7 over the 165 short G10 vectors (numeric value also 7). (4) lrs on the 692 inequalities: 1,031,456 vertices, 0 rays, set identical to the producers'; exact max 32730481/20793600 (152 vertices); H = exactly the Voronoi-relevant vectors of L9 (Voronoi's criterion, all 511 classes, max class minimum 6 < enumeration radius 6.5), so R(L9)^2 = 32730481/20793600 is the exact covering radius. | no contradiction; completeness confirmed independently of Normaliz/PPL |
| Global PPL double description | Rerun started 00:37 UTC, killed by the container restart, restarted 00:53 UTC with timeout 6h. | Not completed: started 00:37 UTC by the rerun agent; killed by the container restart; restarted 00:53 UTC; stopped by me after lrs gave an independent global enumeration (the original run never finished either). Check E of verify2 therefore stays FAIL as originally; it is superseded by lrs + two adjacency closures. |
| SOTA | `review/sota/SOTA.md` (Opus agent). Ivanov-Glushkova repository at HEAD 68ea930 (2026-09-16): 45619 [Т] proved; 28812 [Ч] float only, "not claimed" in the arXiv text (`paper/arxiv-en/bounds-en.tex:162-164`); 21609 also a float candidate. | see issue 1 |

## What a human referee should read first

1. `prestige-geo/chrom/SPEC.md`, all of it (42 lines): the colouring lemma and the strip lemma are the only real mathematics, and both are short.
2. The completeness argument for the vertex list: `prestige-geo/chrom/verify/adjacency_closure.py` (69 lines, docstring states the argument) next to `review/lead/adj_noppl.py`, and the lrs comparison in `review/indep/INDEP.md`.
3. `prestige-geo/chrom/dcert/dcert_28812.json` checked with any independent script. The check per entry is five lines (FORMATS.md part 2). Also check that the short-vector enumeration of G10 is complete: `review/lead/lead_check.py` L6/L7.
4. The SOTA question, issue 1: find the Decomposition.ai report before quoting any gain.

## Commands run by the lead (verbatim, from the repo root unless noted)

- `git fetch origin main cloud-prestige-geo`; `git show origin/main:missions/lean-review.md`; `git checkout -b cloud-review origin/cloud-prestige-geo`
- `pip install sympy python-flint numpy`; `pip install pplpy gmpy2 PyNormaliz` (again after the container restart, plus sympy and python-flint)
- `python3 review/lead/lead_check.py | tee review/lead/lead_check.log` (all PASS, about 1 min)
- Symmetry check of the vertex file (inline Python). The vertex list is closed under -I, and the odd-numbered lines are the negatives of the even-numbered ones, which explains why both producer workers report the same ray count. A first, quadratic version of this inline check ran until the background time limit stopped it; I replaced it with a linear version.
- `python3 review/lead/adj_noppl.py <L9 covrad.json> <L9 vertices.xz> 0 1 review/lead/adj_test_pos.json 2000` (0 missing) and the same with `2000 50` (negative test, 391 missing)
- `python3 review/lead/adj_noppl.py prestige-geo/chrom/covrad/out/E8.covrad.json prestige-geo/chrom/covrad/out/E8.vertices.txt.xz 0 1 review/lead/adj_E8.json` (calibration, 0 missing)
- `nohup python3 review/lead/adj_noppl.py <L9 covrad.json> <L9 vertices.xz> W 2 review/lead/adj_noppl_wW.json` for W = 0, 1 (about 29 min each)
- `cd prestige-geo/chrom && nohup timeout 6h python3 verify/ppl_covrad.py covrad/outL9/lattice_L9.covrad.json covrad/outL9/lattice_L9.vertices.txt.xz review/reruns/ppl_L9.json` (restart after the container restart)
- `pkill -f ppl_covrad.py` (global PPL rerun stopped as redundant, see the PPL row)
- git add/commit/push to `cloud-review` only.

## Deviations and skipped items

- **No Fable anywhere.** Subagents used: Sonnet for the reruns; Opus at effort high for the SOTA check and for the independent falsification. Every subagent got the "follow as worded / report deviations and commands" rule, plus the instructions not to commit and not to act outward.
- The rerun agent ran a copy of `verify2/verify_all.py` with its REPORT.md output path changed, so that `prestige-geo/` stays unmodified.
- The SOTA agent cloned the third-party repositories into the session scratchpad, not into review/, after `gh api` returned 403 for them. It ran 4 WebSearch queries, and its last 3 GitHub code searches hit the rate limit. It could not read arXiv or decomposition.ai.
- The container restarted mid-run. That killed the global PPL job and the independent agent's processes. I reinstalled the packages, restarted the PPL job and resumed the agent.
- The global PPL rerun was stopped unfinished (redundant after lrs). The independent L10 deep-hole search was cut short at 17,600 starts by the container restart and not restarted. The independent agent briefly used 3 cores instead of 2 (about 3 min). It installed scipy and lrslib (apt-get).
- `verify2/verify_direct.py` was not run: it is for a direct 10-dimensional certificate, which this claim does not use.
