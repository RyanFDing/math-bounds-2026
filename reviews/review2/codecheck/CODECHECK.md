# review2 code check: chi(R^10) <= 21609 (cold, adversarial)

Scope: `prestige-geo/records/chrom/README.md` (second section), `chrom/SPEC.md`, `chrom/FORMATS.md`, `chrom/lattice_21609.json`,
`chrom/dcert/dcert_21609.json`, `chrom/covrad/outL10_21609/`, and the code `chrom/verify/bfs_vertices.py`, `chrom/verify2/complete_check2.py`,
`chrom/verify2/verify_direct.py`. Branch cloud-review2 (= origin/cloud-prestige-geo @ 619c595 plus review2/). I started from "the claim is wrong".
All computations ran on one core (`taskset -c 0`).

## Verdicts

**Task A (enumeration and completeness code): no defect found that lets a vertex be missed and still pass.**
- Degenerate vertices are handled correctly. Both scripts take the edge directions from the extreme rays of the full tangent cone {d : A_T d <= 0} over *all* tight constraints (PPL `minimized_generators`). They do not use the rays of a simplicial basis. At vertices with 16 to 19 tight constraints this gives about 130 to 260 edges per vertex.
- The min-ratio step is exact: a float screen keeps every near-minimal candidate, then an exact rational comparison decides. All int64 paths are guarded by proven bounds.
- A hash collision cannot cause a silent loss. A BLAKE2b collision in the producer would be caught by the checker, and a checker false positive needs a 124-bit collision.
- The final list came from a fresh run (see A.5). Provenance does not carry weight anyway, because the closure check ran on the final file.
- The real weakness is **common mode**: `complete_check2.py` is the same algorithm as the producer, on the same library (PPL), with the same endpoint formula. I tested exactly that shared component with my own code that does not use PPL:
  - own exact double description of the tangent cones at 13,020 sampled vertices in three samples, which may overlap. The final sample covers the whole 12,210,822-vertex list and includes **all 588 vertices with 18 or 19 tight constraints**. In total 898,151 extreme rays: **0 differences from PPL**.
  - own exact endpoints for 570,035 edges, with no float screen: **every endpoint is in the list** (exact tuple lookup, no hashing);
  - a negative control against a truncated list misses 7,803 endpoints, so the lookup can fail.
- The orchestrator's rerun of the producer reproduces the result: 12,210,822 vertices, all distinct (`sort -u`), and R2 = 157285879/91411200 attained at 102 vertices.
- The producer has a real resume bug that ends the run early without any error (medium, producer only). I demonstrated it on E8. It did not affect the final list, and `complete_check2.py` detects it (also demonstrated).

**Task B (separation): PASS, with my own code.**
- Gram is positive definite (Sylvester, exact); |det sub| = 21609.
- U = 69/10 >= 4·R2 = 157285879/22852800 (≈ 6.882565). Lw = 139/20 > U.
- Cutoff: 28 >= (√Lw + √U)^2 ≈ 27.6999, checked exactly as m = 283/20 >= 0 and m^2 = 80089/400 >= 4·Lw·U = 9591/50.
- Short vectors: Fincke-Pohst (exact rational LDL^T) and an exact int64 brute force over the box |x_i| <= ⌊√(28 (Q^-1)_ii)⌋ (13,505,625 points) find the same set: **378 nonzero vectors of G10 with |v|^2 < 28 (189 up to sign)**, min |v|^2 = 13347/800 ≈ 16.684.
- Certificates: all 189 entries exist, with no extras and no duplicates, and every entry's v lies in G10. Each one passes the exact check: mu >= 0, h integer, t > 0, (2t)^2 >= Lw·(w.w).
- **Min certified D^2 = 7** (exactly 7, attained by 120 of the 189), against Lw = 6.95 and U = 6.9.
- The colouring lemma is applied correctly, the diameter step is right, and the covering-radius bound does not depend on H. H is also exactly the Voronoi-relevant set (1614 vectors).

The bound chi(R^10) <= 21609 survives this review, provided the final 12,210,822-vertex list is complete. That is shown by the authors' PPL-based closure check, and supported by my PPL-free checks on the shared component. A fully PPL-free global confirmation of the whole list (the lrs run that the orchestrator started) is **not** part of this report.

## Issues ranked by severity

| # | severity | where | issue |
|---|---|---|---|
| 1 | **medium (independence of the completeness proof; not an error found)** | `verify2/complete_check2.py:120-128,142-147` vs `verify/bfs_vertices.py:41-58`; README "Checked independently" | **The completeness check shares its method with the producer.** Producer and checker build the same object: a PPL `C_Polyhedron` of the tight rows, whose `minimized_generators()` rays become the edge directions. Both then take the same min-ratio endpoint (float screen, then exact) and the same canonical form (D, c)/gcd. If PPL dropped an extreme ray at some vertices, both would miss the same edges, so the closure check would not be an independent safeguard against PPL errors. (Losing a vertex would need about 10 coordinated misses, because the graph is 10-connected by Balinski, so this is unlikely.) What is genuinely independent is only the code (different author, different hash, different parsing), the exact feasibility test and the pointedness test. My own double description agrees with PPL on all 898,151 rays sampled (see checks A.3, A.4, A.9), which addresses the shared component on a sample only. A global enumeration without PPL (lrs, as was done for 28812) would close the gap. README should not call the closure check independent of the producer's method. |
| 2 | **medium (producer correctness on resume; did not affect the final list)** | `verify/bfs_vertices.py:128-134` (and 88-91, 106) | **The BFS can resume and stop early without an error.** The visited set is replaced (`os.replace`, l.132) before `state.json` is written (l.134). After a crash between these two lines, the resumed run re-expands level lvl. All neighbours are already in `visited.npy`, so the run gets nnew = 0, truncates the next front file, prints `DONE` and writes a summary with a too-small `n_vertices`, while `vertices.txt` holds extra lines that were never expanded. Demonstrated on E8 with a copy that crashes at that point (`review2/big/resume_test/bfs_crash.py`, log `resume_test.log`): the correct result is 19,440 vertices; the resumed result is `DONE 12583 vertices`, with 18,815 lines in the file. A crash between l.127 and l.132 instead duplicates a level in `vertices.txt`. `state.json` is written non-atomically (l.105, l.134). There is no single-instance lock (l.106), which is what caused the 2026-12-08 02:2x UTC "concurrent-instance corruption". Mitigation: `complete_check2.py` reports this truncated list as not ok (4,992 missing endpoints; `resume_test.log`). The final run printed no "resuming" line (A.5), so this code path was not taken. |
| 3 | low (provenance) | `covrad/outL10_21609/complete2_w*.json`, `verify_direct.log`, README | The 1.0 GB vertex file is not in git. None of the check outputs record a hash of the file they read. The link "sha256 9b2f18... = the file that verify_direct and complete_check2 passed" therefore rests on the timeline (BFS finished 03:32 UTC; verify_direct committed 04:02; complete2 ran 07:32-08:18), on path names, and on matching counts (list_size 12,210,822 = BFS total = verify_direct count, 0 duplicates). The rerun under review2/big/bfs reproduces the count, the distinctness and R2 (A.6); its line order differs (W=2), so the sha256 cannot be compared. |
| 4 | low | `complete_check2.py:164` | `ok` does not require `duplicates_in_list == 0`; duplicates are only reported. Soundness is unaffected, but the vertex *count* in the README depends on this field (it is 0 in all four outputs). |
| 5 | low | `complete_check2.py:48`, `verify_direct.py:89` | `np.fromstring(..., sep=' ')` (deprecated) stops at the first unparsable token and returns a shorter array, which only a size check modulo n+1 catches. If a malformed block happened to be divisible by n+1, rows could be lost or misaligned without an error. Misaligned rows would fail the feasibility or vertex tests; lost rows would show up as a count mismatch. The counts match, so this did not happen here. |
| 6 | low | `complete_check2.py:20-37` | The "128-bit" membership hash is two linear hashes mod 2^64 with odd multipliers below 2^63, about 62 bits each, so roughly 124 bits. A false "present" would need a collision with probability around 2^-70 over all pairs. This is negligible, and it could matter only if the list were actually incomplete. |
| 7 | low | `verify_direct.py:75-76,115-126` | The float-determinant rank test bounds the error by n^2·eps·Hadamard and leaves out the LU growth factor. Even with the worst growth factor 2^(n-1) the error is about 4e-4, far below 0.5, so the test is fine. It is also redundant: `complete_check2.py` checks pointedness exactly, and so do my DD checks. |
| 8 | low (documentation) | `chrom/SPEC.md` (whole file) | SPEC.md is still the 28812 spec: strip lemma, Lw = 33/5, cutoff 27, "chi(R^10) <= 28812". The direct route used for 21609 is specified only by the last line of FORMATS.md and the README. There is no SPEC text for 21609, and the closure (Balinski) argument is not written in SPEC.md. |
| 9 | info | `bfs_vertices.py:112-116` | The candidates for the maximum are kept with relative float bands of 1e-9. The exact maximum is correct, but `vertices_at_max_among_candidates` could in principle undercount when fmax jumps by just over 1e-9. `verify_direct` B5 recomputes the maximum exactly over all vertices (102). |
| 10 | info | `bfs_vertices.py:51-52` | An unbounded ray makes `r.min()` fail on an empty array, so the script fails loudly rather than silently. |

## Checks done (Task A)

**A.1 Reading the code.** The edge-generation argument behind both scripts is sound:
- x is a vertex if and only if it is feasible and its tangent cone T_x = {d : a_i·d <= 0, i tight} is pointed (no lines).
- The edges at x correspond one-to-one to the extreme rays of T_x, including at degenerate x.
- For an extreme ray d, the step length is s* = min over a_i·d > 0 of slack_i/(2D·a_i·d), and s* > 0 because tight rows have a_i·d <= 0.
- The other endpoint (2A c + B d)/(2DA) (`bfs_vertices.py:58`; same formula in `complete_check2.py:146`) is that edge's other vertex. I re-derived it from the scaled constraint D·HH_i − 2 GH_i·c >= 0.
- The float screens (1e-7 in the producer, 1e-9 in the checker) are many orders of magnitude wider than the float error of about 1e-15, so the true minimiser is always among the candidates compared exactly.
- int64 guards: `bfs_vertices.py:34,49` and `complete_check2.py:113,132` bound every sum by n·max|c|·max|GH| (and D·max HH) below 2^62. The reported files ran entirely on the fast paths, which are proven safe.
- The checker's `ok` (l.164) requires no missing endpoints, no infeasible point, no point that is not a vertex, no unbounded ray, and ncheck > 0. Its four workers (k mod 4) checked 3,052,706 + 3,052,706 + 3,052,705 + 3,052,705 = 12,210,822 rows = list_size, with start_line 0 and last_idx 12,210,822. So every listed vertex was checked.
- Closure plus "every listed point is a vertex" plus connectivity of the vertex graph (Balinski) means the list is complete. P is bounded (no unbounded rays).

**A.2 complete_check2 can fail (L9, own runs).**
- Full L9 list, first 3,000 vertices: 0 missing, ok.
- List with every 100th line dropped: 294 missing endpoints out of 3,000 vertices, ok = false.
(`cc2_L9_tests.log`)

**A.3 PPL extreme rays against my own double description at vertices from levels <= 8.**
- `ray_check.py` builds the cone from a simplicial start, adds one constraint at a time, and tests adjacency algebraically: rank of A restricted to Z(p) ∩ Z(q) equals n−2 (exact flint ranks).
- Sample: 4,288 vertices from the first 1,295,501 of the rerun list. All 288 vertices with 18 or 19 tight constraints in those levels were included; the rest is a reservoir sample over the classes 15-17, 11-14 and 10.
- Result: 291,406 rays, **0 mismatches** with PPL, and every ray is verified extreme (feasible, tight rank 9). (`ray_check_early.json/.log`)

**A.4 Same comparison, plus exact endpoints and exact membership.**
- 3,344 vertices from levels <= 7 (all 144 with 18-19 tight), 223,805 rays: 0 mismatches.
- 205,283 distinct exact endpoints, computed by an exact min over all 1614 facets with no float screen: **all present** in the list (exact tuple lookup).
- Negative control: the same check against the first 1,000,000 lines only reports 7,803 endpoints missing. (`ray_check_member_early.json`, `ray_check_negcontrol.json`)

**A.9 Same comparison on the complete rerun list** (`ray_check_full.json/.log`).
- Streamed all 12,210,822 vertices. Every one is feasible (exact int64 with an asserted bound). Tight-count histogram: {10: 8,319,744, 11: 2,999,034, 12: 713,208, 13: 142,776, 14: 17,826, 15: 3,204, 16: 10,836, 17: 3,606, 18: 552, 19: 36}. That gives 3,891,078 non-simple vertices with a maximum of 19 tight, matching `verify_direct.log`.
- Sample: all 588 vertices with 18 or 19 tight constraints, plus reservoir samples of 2,000 (15-17), 2,200 (11-14) and 600 (simple). 5,388 vertices, 382,940 rays.
- Result: **0 PPL/own-DD mismatches**, 0 rays that are not extreme, and all **364,752** distinct exact endpoints are in the list.
- Also checked: the 8 maximum-norm candidates in the rerun's `state.json` lie in P and have norm exactly 157285879/91411200 (`maxvertex_check.log`). So R2 is attained in P = Vor(L10) and is a lower bound too.

**A.5 Was the final list from the clean restart?** From `bfs_final.log` and git history (8dafaf9, 4cb94b4, 523a843):
- After the container restart, two instances resumed at level 12 (two "resuming at level 12" lines and a doubled level-13 line).
- **Both died:** one with FileNotFoundError `cand_13_0.txt` in main, the other with a ValueError in a worker. The ValueError comes from a front line with 10 instead of 11 numbers, i.e. an interleaved write.
- The "=== clean restart 02:45:21 UTC" segment then prints levels 1-17 exactly once, with **no "resuming" line**. So `state.json` was absent and the code took the fresh path:
  - `vertices.txt` is truncated (l.99);
  - `visited.npy` is rewritten (l.98);
  - every front file and every candidate file is written with mode "w" before it is read (l.72, l.110).
- Stale files from the corrupted run therefore could not leak in, whether or not the directory was cleaned. Per-level counts of the clean run equal the first run's for levels 1-12, as expected for this deterministic code.
- This is strong evidence from the log, but the repository alone cannot prove it (issue 3). The provenance does not carry weight anyway: `complete_check2.py` and `verify_direct.py` ran on the final file, and they would catch both the truncation mode (shown in A.7) and duplicates.

**A.6 Reproduction.** The orchestrator's rerun of `bfs_vertices.py` with W=2 under review2/big/bfs was not started by me; I only read its output. It finished with `n_vertices` 12,210,822, `R2_upper` 157285879/91411200, 102 vertices at the maximum, 17 levels, in 7,281 s. The per-level totals I saw (levels 8-12) equal the original's. All 12,210,822 lines are distinct (`sort -u | wc -l`). The line order differs from the original (W=2 instead of 4), so the README's sha256 cannot be compared.

**A.7 Resume-bug demonstration** (issue 2), on E8 with 240 facets:
- reference run: 19,440 vertices;
- run crashed at the l.132/134 gap and then resumed: `DONE 12583 vertices`, with 18,815 lines in `vertices.txt`;
- `complete_check2.py` on that list: 4,992 missing endpoints, ok = false. (`resume_test.log`)

**A.8 Hash collisions.**
- Producer visited set: 16-byte BLAKE2b of `repr` of a canonical Python-int tuple. For 1.2e7 items the collision probability is about 2e-25. A collision would drop a vertex, which the checker would then report as missing, so it fails safe.
- Checker: see issue 6.

## Checks done (Task B)
`sep_check.py` (own code; log `sep_check.log`):

| check | result |
|---|---|
| dcert gram/sub == lattice gram/sub; covrad and facets gram == lattice gram; covrad facets == facets.json; index fields 21609 | PASS |
| Gram symmetric and positive definite (all 10 leading minors > 0, exact; det G = 5508110403/163840000) | PASS |
| \|det sub\| = 21609 (exact fmpz) | PASS |
| R2_upper in covrad = 157285879/91411200; U = 69/10 >= 4R2 = 157285879/22852800 (margin 0.01744) | PASS |
| Lw = 139/20 > U (margin 1/20) | PASS |
| 28 >= (√Lw+√U)^2: m = 28 − Lw − U = 283/20 >= 0 and m^2 = 80089/400 >= 4·Lw·U = 9591/50 | PASS (float 27.69991) |
| Enumeration |v|^2 < 28 in G10: Fincke-Pohst (exact LDL^T, Q = S G S^T) == box brute force (exact int64, 13,505,625 points) | PASS, 378 vectors, 189 up to sign, symmetric |
| Certificates: one per v up to sign, no extras or duplicates, each v in G10 (exact solve) | PASS |
| Each certificate: mu >= 0, h integer of length 10, t = w·v/2 − β > 0, (2t)^2 >= Lw·w·w (exact) | PASS 189/189 |
| min certified D^2 | **7** exactly (120 vectors); next 7.0447, 7.0986, 7.415, ... |
| all 381 h used in certificates are among the 1614 facet vectors | yes (not required) |
| Negative tests (`sep_check_negtests.log`): one entry dropped → FAIL B5a; one mu negated → FAIL; one mu ×50 → FAIL (inequality); Lw = 71/10 → FAIL. (Doubling a mu still passes, which is correct: any mu >= 0 gives a valid bound.) | checker discriminates |

Mathematics (re-derived):
- **Colouring lemma (SPEC §1).** For this route it applies with δ^2 = U = 69/10, because diam(V)^2 = 4R^2 <= 4·R2_upper <= U < Lw <= min D(v)^2.
  - Inside the certified range, D^2 >= 7 > 6.95.
  - Beyond the cutoff, |v|^2 >= 28 gives D(v) >= |v| − diam >= √28 − √6.9 ≈ 2.6647, so D^2 >= 7.10.
  - No strip lemma is used. Its D(v) = dist(V, V+v) = dist(v, V−V) = dist(v, 2V) = 2·dist(v/2, V), using V = −V convex.
  - The dual certificate is valid: V ⊆ {2x·h <= h·h} for every lattice vector h, so w·x <= β on V and dist(v/2, V) >= t/|w|.
- **diam = 2R.** diam V <= 2·max|x| = 2R by the triangle inequality, and the points x and −x in V give 2R. So diam^2 = 4R^2 exactly.
- **H-independence.** Vor(L) ⊆ P_H for any finite set H of lattice vectors, so R^2 = max over Vor of |x|^2 <= max over P_H of |x|^2 = max over the vertices of P_H (convex function, bounded polytope). The bound therefore does not need H to be complete or relevant.
- **H is exactly the relevant set anyway** (`relvec_check.py`): own exact enumeration of L10 up to norm 7 (7,956 vectors); all 1,023 classes of L/2L are hit, and the largest class minimum is 6. Voronoi's criterion gives exactly 1,614 relevant vectors, **equal to H**. So, given completeness, R(L10)^2 = 157285879/91411200 is exact, as the README says.

## Commands run (verbatim; cwd /home/user/idea-loop unless a `cd` is shown)
- `cd /home/user/idea-loop && git status | head -5 && date && TZ=America/Los_Angeles date && ls prestige-geo/chrom/ prestige-geo/chrom/verify prestige-geo/chrom/verify2 prestige-geo/chrom/covrad/outL10_21609/ && ls -la review2 2>/dev/null; cat .gitignore`
- `cd /home/user/idea-loop && git check-ignore -v review2/big/x; cat review2/.gitignore 2>/dev/null; ls review2/big review2/sota; awk '/^#/{print NR": "$0}' prestige-geo/records/chrom/README.md`
- `cd /home/user/idea-loop && cat prestige-geo/chrom/SPEC.md prestige-geo/chrom/FORMATS.md`
- `cd /home/user/idea-loop && sed -n 24,200p prestige-geo/records/chrom/README.md; cat prestige-geo/chrom/verify2/REPORT.md`
- `cd /home/user/idea-loop && wc -l prestige-geo/chrom/verify/bfs_vertices.py prestige-geo/chrom/verify2/*.py && cat -n prestige-geo/chrom/verify/bfs_vertices.py`
- `cd /home/user/idea-loop && git log --oneline origin/cloud-prestige-geo | head -40; for c in 8dafaf9 4cb94b4 523a843; do echo "=== $c"; git show --stat $c | head -40; done`
- `cd /home/user/idea-loop && git show 8dafaf9 | tail -20; git show 4cb94b4:prestige-geo/chrom/covrad/outL10_21609/bfs.log; echo ======; cat prestige-geo/chrom/covrad/outL10_21609/bfs_final.log; cat prestige-geo/chrom/covrad/outL10_21609/bfs_summary.json; cat prestige-geo/chrom/covrad/outL10_21609/.gitignore`
- `cd /home/user/idea-loop && ls -la prestige-geo/chrom/covrad/outL10_21609/ prestige-geo/chrom/covrad/outL10_21609/bfs 2>&1 | head -50; df -h /home/user | tail -1; free -g; nproc; uptime`
- `cd /home/user/idea-loop && cat -n prestige-geo/chrom/verify2/complete_check2.py`
- `cd /home/user/idea-loop/prestige-geo/chrom/covrad/outL10_21609 && for k in 0 1 2 3; do cat complete2_w$k.json; echo; done; head -5 complete2_w0.log; tail -3 complete2_w3.log; cat complete_w0.log run.log verify_direct.log PIPE_FAIL nmz.log`
- `cd /home/user/idea-loop && cat -n prestige-geo/chrom/verify2/verify_direct.py`
- `cd /home/user/idea-loop/prestige-geo/chrom && python3 -c "...print keys/fields of lattice_21609.json, dcert_21609.json, L10_21609.covrad.json, L10_21609.facets.json..."; ls ../chrom/covrad/; ls covrad/outL9 2>/dev/null | head` (inline inspection script)
- `cd /home/user/idea-loop && python3 -c "import flint, ppl, PyNormaliz, sympy, numpy, scipy; print(flint.__version__, numpy.__version__)"; which lrs lrsnash scdd 2>&1 | head; ps aux --sort=-%cpu | head -8; git show origin/cloud-review:review/REVIEW.md | head -80`
- `mkdir -p /home/user/idea-loop/review2/codecheck && ls -la /home/user/idea-loop/review2/big/ /home/user/idea-loop/review2/big/bfs | head; ls /home/user/idea-loop/review2/`
- `cd /home/user/idea-loop && python3 -c "...flint: Q = S G S^T, diagonal of Q^-1, box bounds..."` (inline)
- `cd /home/user/idea-loop && sed -i '/^Szinv = /d' review2/codecheck/sep_check.py && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 0 python3 review2/codecheck/sep_check.py 2>&1 | tee review2/codecheck/sep_check.log`
- `cd /home/user/idea-loop && grep -n "dcert_21609\|^D = " review2/codecheck/sep_check.py`
- `cd /home/user/idea-loop && sed -i "13s|.*|D = json.load(open(sys.argv[1] if len(sys.argv) > 1 else ROOT + 'dcert/dcert_21609.json'))   # optional arg: alternative dcert (negative tests)|" review2/codecheck/sep_check.py && sed -n 13p review2/codecheck/sep_check.py && python3 - <<'EOF' ...(writes review2/big/neg_drop.json, neg_mu.json (mu x2), neg_lw.json)... EOF` then `for f in neg_drop neg_mu neg_lw; do echo "== $f"; taskset -c 0 python3 review2/codecheck/sep_check.py review2/big/$f.json | grep -E "FAIL|RESULT"; done 2>&1 | tee review2/codecheck/sep_check_negtests.log`
- `cd /home/user/idea-loop && python3 - <<'EOF' ...(writes review2/big/neg_mu.json (mu negated), neg_mu50.json (mu x50))... EOF` then `for f in neg_mu neg_mu50; do echo "== $f"; taskset -c 0 python3 review2/codecheck/sep_check.py review2/big/$f.json | grep -E "FAIL|RESULT"; done 2>&1 | tee -a review2/codecheck/sep_check_negtests.log`
- `cd /home/user/idea-loop && python3 - <<'EOF' ...(small edits to review2/codecheck/ray_check.py)... EOF` (three times) and `taskset -c 0 python3 review2/codecheck/ray_check.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json review2/big/bfs/vertices.txt 20000 200 1 2>&1 | tail -5` (smoke tests; also with `100000 100 2`)
- `cd /home/user/idea-loop && sed -i 's/^idx_hi = .../...; rng.shuffle(idx_hi)/' review2/codecheck/ray_check.py && grep -n "idx_hi = " review2/codecheck/ray_check.py; git log -3 --format='%h %s%n%b' 1ea3102 | head -30; git show 1ea3102 --stat | tail -8; cat prestige-geo/chrom/verify2/run.log | tail -30`
- `cd /home/user/idea-loop/prestige-geo/chrom/covrad/outL9 && python3 -c "import json; c=json.load(open('lattice_L9.covrad.json')); print(c.keys())"; ls -la; xzcat lattice_L9.vertices.txt.xz | head -3`
- `mkdir -p /home/user/idea-loop/review2/big/cc2test && cd /home/user/idea-loop && xzcat prestige-geo/chrom/covrad/outL9/lattice_L9.vertices.txt.xz > review2/big/cc2test/L9.txt && awk 'NR==1 || (NR%100)!=37' review2/big/cc2test/L9.txt > review2/big/cc2test/L9_drop1pct.txt && wc -l review2/big/cc2test/*.txt && cd prestige-geo/chrom && (taskset -c 0 python3 verify2/complete_check2.py covrad/outL9/lattice_L9.covrad.json ../../review2/big/cc2test/L9.txt --max-vertices 3000 --out ../../review2/big/cc2test/pos.json | tail -1; taskset -c 0 python3 verify2/complete_check2.py covrad/outL9/lattice_L9.covrad.json ../../review2/big/cc2test/L9_drop1pct.txt --max-vertices 3000 --out ../../review2/big/cc2test/neg.json | tail -1) 2>&1 | tee ../../review2/codecheck/cc2_L9_tests.log`
- `cd /home/user/idea-loop/review2/big/bfs && ls -la && cat state.json; wc -l vertices.txt` (read-only look at the orchestrator's rerun; also several `python3 -c "...print state.json lvl/total/seconds..."`, `date`, `uptime`, `ps aux --sort=-%cpu | head`)
- `cd /home/user/idea-loop/prestige-geo/chrom && cat pipeline_21609.sh; git log origin/cloud-prestige-geo --format='%h %ad %s' --date=iso -12 | cat`
- `cd /home/user/idea-loop && taskset -c 0 python3 review2/codecheck/relvec_check.py 2>&1 | tee review2/codecheck/relvec_check.log`
- `cd /home/user/idea-loop && nohup taskset -c 0 python3 review2/codecheck/ray_check.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json review2/big/bfs/vertices.txt 1295501 5000 3 - review2/codecheck/ray_check_early.json > review2/codecheck/ray_check_early.log 2>&1 &`
- `cd /home/user/idea-loop && nohup taskset -c 0 python3 review2/codecheck/ray_check.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json review2/big/bfs/vertices.txt 421721 4000 5 review2/big/bfs/vertices.txt review2/codecheck/ray_check_member_early.json > review2/codecheck/ray_check_member_early.log 2>&1 &`
- `cd /home/user/idea-loop/prestige-geo/chrom/covrad && ls out | head; python3 -c "import json; c=json.load(open('out/E8.covrad.json')); print(c.keys(), len(c.get('facet_vectors',[])))"`
- `cd /home/user/idea-loop && mkdir -p review2/big/resume_test && cp prestige-geo/chrom/verify/bfs_vertices.py review2/big/resume_test/bfs_crash.py && python3 - <<'EOF' ...(insert after the os.replace line: if os.environ.get("CRASH_AT") == str(lvl): os._exit(1))... EOF` then `diff prestige-geo/chrom/verify/bfs_vertices.py review2/big/resume_test/bfs_crash.py; cd review2/big/resume_test && F=/home/user/idea-loop/prestige-geo/chrom/covrad/out/E8.covrad.json; rm -rf ref crash; (taskset -c 0 python3 bfs_crash.py $F ref 1 | tail -2; grep -vc '^#' ref/vertices.txt; CRASH_AT=3 taskset -c 0 python3 bfs_crash.py $F crash 1; echo "exit $?"; taskset -c 0 python3 bfs_crash.py $F crash 1 | tail -3; grep -vc '^#' crash/vertices.txt; cat crash/summary.json) 2>&1 | tee /home/user/idea-loop/review2/codecheck/resume_test.log`
- `cd /home/user/idea-loop/prestige-geo/chrom && taskset -c 0 python3 verify2/complete_check2.py covrad/out/E8.covrad.json ../../review2/big/resume_test/crash/vertices.txt --out ../../review2/big/resume_test/cc2_crash.json | tail -1 | tee -a ../../review2/codecheck/resume_test.log`
- `cd /home/user/idea-loop && head -n 1000001 review2/big/bfs/vertices.txt > review2/big/trunc_1M.txt && taskset -c 0 python3 review2/codecheck/ray_check.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json review2/big/bfs/vertices.txt 421721 500 5 review2/big/trunc_1M.txt review2/codecheck/ray_check_negcontrol.json 2>&1 | tail -1 | tee review2/codecheck/ray_check_negcontrol.log | python3 -c "...print summary fields..."`
- `cd /home/user/idea-loop && taskset -c 0 python3 -c "...exact feasibility and norm of the 8 cand_max vertices of review2/big/bfs/state.json..." 2>&1 | tee review2/codecheck/maxvertex_check.log`
- `cd /home/user/idea-loop && nohup sh -c 'until [ -f review2/big/bfs/summary.json ]; do sleep 30; done; taskset -c 0 python3 review2/codecheck/ray_check.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.facets.json review2/big/bfs/vertices.txt 0 6000 7 review2/big/bfs/vertices.txt review2/codecheck/ray_check_full.json' > review2/codecheck/ray_check_full.log 2>&1 &`
- waiting loops of the form `until grep -qE "seconds|Traceback|Error" <log>; do sleep 10; done; tail ...` and `until [ -f review2/big/bfs/summary.json ] || ! pgrep -f "bfs_vertices.py" >/dev/null; do sleep 30; done`
- `cd /home/user/idea-loop/review2/big/bfs && cat summary.json; ls; cat ../../codecheck/ray_check_full.log | head`
- `cd /home/user/idea-loop/review2/big/bfs && grep -vc '^#' vertices.txt; grep -v '^#' vertices.txt | LC_ALL=C taskset -c 0 sort -u -S 1G --parallel=1 -T /home/user/idea-loop/review2/big | wc -l`

Heredoc and inline `python3 -c` bodies used only for inspection or small file edits are abbreviated above as `...(what they did)...`. All substantive computations are in the scripts in review2/codecheck/, run with the command lines shown.


## Deviations / skipped
- I did not run a full PPL-free closure check over all 12.2M vertices. The estimate was more than 6 hours on one core in pure Python, while three other heavy jobs were running. Instead I checked samples (A.3, A.4, A.9): 13,020 vertices, 898,151 rays and 570,035 endpoints, covering every vertex with 18 or 19 tight constraints. A global independent enumeration (lrs) is running under the orchestrator and is not part of this report.
- I did not rerun the producer BFS myself. The orchestrator's rerun in review2/big/bfs supplied the vertices I sampled; I only read its files.
- To demonstrate the resume bug I copied `bfs_vertices.py` into review2/big/resume_test/ and added one line that crashes there. Nothing under prestige-geo/ was edited.
- I ran `complete_check2.py` (their code) only for its negative and positive tests (A.2, A.7). Part B uses no producer code.
- The command list abbreviates heredoc and inline python bodies (noted there); everything else is verbatim.
- Two small edits to my own scripts while working: `sep_check.py` gained an optional dcert-path argument, and `ray_check.py` was refactored to stream with reservoir sampling. Both were done before the reported runs.
- No commits, no pushes, nothing outward, no subagents, no Fable models.
