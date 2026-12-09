# Review of the claim chi(R^10) <= 21609 (prestige-geo, branch cloud-prestige-geo @ 619c595)

Run review2, 2026-12-08/09 (Opus lead). I assumed the claim was wrong and tried to break it, concentrating on the step named as weakest: the completeness of the 12,210,822-vertex list produced by the BFS, and the BFS code itself.

## Verdict: HOLDS. The mathematics and the computation are correct; three independent enumerations agree. The SOTA framing has the same open question as before.

- **The vertex list is complete, shown by a method independent of the producers'.** I wrote my own enumeration of the Delaunay tiling of L10 modulo translations (`review2/delaunay/deltile.py`). It uses no producer code, does not use the facet list H, and does not use the BFS.
  - It finds 1,060,476 Delaunay cell classes mod L10 (176,746 orbits under {±w^k}).
  - Completeness is certified by the exact **volume identity**: sum of 10!·vol over the cell classes = 3,628,800 = 10! (lattice coordinates). A missing class would make the sum fall short.
  - It gives exactly **12,210,822** vertices of Vor(0), with exact max |x|^2 = **157285879/91411200**, attained at 102 vertices.
  - The sorted canonical vertex set is **identical** to the producers' list (sha256 of the sorted list 711ca235…, both sides).
  - A separate Opus agent reviewed this program and rechecked **all** 176,746 cells with its own exact code (empty sphere, cospherical set, volume by its own triangulation, orbit sizes, group): 0 bad (`review2/delcheck/DELCHECK.md`).
- **The claimed file is reproduced byte for byte.** Rerunning the producers' BFS with 4 workers gives a vertex file with sha256 **9b2f1816…bd, exactly as claimed** (`rerun/BFS4.md`). The 2-worker rerun differs only in line order. verify_direct passes again on the rerun, and complete_check2 passes on a 1/16 sample (`rerun/RERUN.md`).
- **So H is exactly the Voronoi-relevant set and R^2 is exact.** The Delaunay vertex set equals vert(P), so P = Vor(L10) and 157285879/91411200 is the exact squared covering radius. This also agrees with the code checker's own enumeration of the 1614 relevant vectors.
- **Separation was rechecked with independent code** (`codecheck/CODECHECK.md`). Two independent enumerations find 189 vectors (up to sign) in G10 with |v|^2 < 28, all certified, with min D^2 = 7 exactly. The constants Lw = 139/20 > U = 69/10 >= 4R^2 and the cutoff 28 >= (√Lw + √U)^2 were checked exactly. The colouring lemma is applied correctly.
- **The producer code has no defect that could lose a vertex.** It does have a real resume bug that can end a run early without an error. It did not affect the final list.
- **SOTA:** 45619 (Ivanov-Glushkova) is still the best previous bound I can verify. ivaleo/Chromatic HEAD is unchanged (68ea930, 2026-09-16) and lists 21609 only as a "candidate without a trusted certificate". The "Decomposition.ai, November 2026" bound of 31213, cited third-hand, is still unverifiable from here. Against 45619 the gain is -24010 (-52.6%); against 31213 it would be -9604 (-30.8%).
- **A global enumeration with lrs also agrees.** lrs reverse search on the 1614 inequalities (exact GMP arithmetic, 6.4 h on one core) finishes with `vertices=12210822 rays=0`, and its vertex set is **identical** (`lrs/LRS.md`). Three methods that share no code now give the same vertex set: the producers' PPL BFS, my Delaunay tiling and lrs.

## Issues, ranked by severity

| # | severity | where | issue |
|---|---|---|---|
| 1 | **medium (claim framing)** | `prestige-geo/records/chrom/README.md` (21609 section: "Previous proven bound 45619", "-52.6%") | **Same SOTA gap as review issue 1.** The cited Decomposition.ai bound chi(R^10) <= 31213 ("rational-verified") is still unverifiable: decomposition.ai is not reachable from here, and web and GitHub searches find nothing (`sota/SOTA2.md`). 21609 is below it either way, so "best known" survives. Only the size of the gain depends on it. Quote both gains, or say "vs the best verifiable bound 45619". |
| 2 | **medium (documentation; addressed here)** | README 21609 step 2 "Checked independently … completeness"; `verify2/complete_check2.py:120-128,142-147` vs `verify/bfs_vertices.py:41-58` | **The completeness check shares its method with the producer.** Both build the tight cone in PPL, take its extreme rays as edge directions, and use the same min-ratio endpoint. A PPL fault would hit both. The code check found 0 differences between PPL and its own double description on 13,020 sampled vertices (898,151 rays), including all 588 vertices with 18–19 tight constraints. **This is now moot:** the Delaunay enumeration shares nothing with them and gives the same set. The README should not call the closure check method-independent; it should cite an independent global check (this one) instead. |
| 3 | medium (producer code; did not affect the result) | `prestige-geo/chrom/verify/bfs_vertices.py:128-134`, l.106 | **The BFS can resume and stop early without an error.** visited.npy is replaced before state.json is written, so a crash between those two lines makes a resumed run print `DONE` with too few vertices. The code check demonstrated this on E8: `DONE 12583` instead of 19440. There is also no single-instance lock, which caused the 12-08 corruption. The final run never took the resume path, and complete_check2 detects this failure, both demonstrated. Fix it before reusing the code (write state atomically, before or together with visited; take a lock). |
| 4 | low (provenance; resolved here) | README "Vertex file (1.0 GB, not in git) … sha256 9b2f18…" | No check log records the hash of the file it read. **Resolved:** the W=4 rerun reproduces the sha256 byte for byte, and its set equals the Delaunay set. |
| 5 | low (documentation; fixed in `review2/SPEC_fixed.md`) | `prestige-geo/chrom/SPEC.md` | SPEC.md still describes only the 28812 strip route, and its completeness clause ("Normaliz and PPL vertex sets must agree") was never met (review issue 2). The 21609 statement exists only in the README, and the completeness lemma (adjacency closure + connectivity of the vertex graph) is stated nowhere. `SPEC_fixed.md` states both claims, the lemma with proof, and the independent corroborations. |
| 6 | low (probabilistic step) | `verify2/complete_check2.py` (membership hash ~124 bits); `bfs_vertices.py` visited set (128-bit BLAKE2b) | Hash membership is probabilistic, with a negligible failure chance (~1e15 queries · 2^-124). The Delaunay check uses exact keys, so the conclusion does not rest on hashing. |
| 7 | low | `complete_check2.py:164` | `ok` does not require `duplicates_in_list == 0`. The vertex count relies on that field, which is 0 in every run, and also 0 in sort -u of the reruns. Also, `np.fromstring` could silently truncate a line (code check, low). |
| 8 | info (wording) | README "Construction (theirs, rationalised by us)" | As for 28812 (review issue 5), the proved lattice is the 1/24-rounded one, not Ivanov-Glushkova's float lattice. "Rationalised" is accurate. The proof covers exactly `lattice_21609.json`, and that is all the bound needs. |
| 9 | info (margins) | `dcert_21609.json` | 4R^2 = 6.88257 <= U = 6.9 < Lw = 6.95 <= min D^2 = 7. The margins are small but exact. No floating point is involved anywhere in the decision. |
| 10 | info | README "lower bound 729 (Davies 2026)" | Still confirmed only by secondary sources (search snippet of arXiv 2610.12301; arXiv returns 403 here). |
| 11 | low (my own tool; fixed) | `review2/delaunay/deltile.py` docstring | The delcheck agent noted that my docstring overstated the certificates. Flip candidates are screened in float (margin 1e-7 against an actual error of about 1e-14), and emptiness is inductive rather than rechecked, so the volume identity is proof-grade only together with the exact recheck in `delcheck/`. The docstring now says so and records the exact commands. |

## What was checked (and by whom)

| step | check | result |
|---|---|---|
| Colouring lemma, direct route | Re-derived (SPEC_fixed §1–2): D(v) = 2 dist(v/2, V) since V − V = 2V; diam(V) <= 2 max_V\|x\| <= 2 max_P\|x\| for any finite H. Also checked independently by the code check. | correct |
| Completeness of the 12.2M list (weakest step), **lead's new check** | `delaunay/deltile.py`: Delaunay tiling by facet flips (empty-sphere pencil, exact), mod translations and {±w^k} (W integer, W^T G W = G, det 1, checked). Calibrated on E8 (19,440 vertices, identical to the producers' E8 file) and on L9 of the 28812 claim (1,031,456, identical; volume identity 9! exact; max 32730481/20793600). L10: 176,746 orbits, 1,060,476 classes, Σ 10!vol = 10! exactly, 12,210,822 vertices, max r^2 = 157285879/91411200 (102 vertices); 2,219,328 facet flips; 6420 s on 2 cores. | PASS; set identical to producer BFS (`delaunay/compare_L10.txt`) |
| Recheck of the lead's tool (Opus agent) | `delcheck/`: exact recheck of all 176,746 cells (no float or PPL in any deciding step): empty sphere and exact cospherical set, volume by own placing triangulation, determinant for simplices, orbit sizes, group = <W, −I> of order 6, volume sum = 10!, short-vector list complete (8,634 = exact count); negative controls flagged. | 0 bad; valid certificate |
| Producer BFS rerun (Sonnet agent; lead) | W=2: DONE 12,210,822, R2 equal, 102 at max, no duplicates, closed under −I; verify_direct ALL PASS; complete_check2 sample 1/16: 0 missing. W=4 (lead): sha256 = claimed 9b2f1816…bd. | PASS |
| Code review of BFS / complete_check2 / verify_direct (Opus agent) | Full tangent cone (not simplicial), exact min-ratio, int64 guards, hashing, resume logic, provenance; own PPL-free double description on 13,020 vertices (0 differences), 570,035 exact endpoints all present; negative controls. | no defect that loses a vertex; issues 2, 3, 6, 7 |
| Separation (Opus agent, own code) | PD Gram, index 21609, exact constants and cutoff; Fincke-Pohst and box brute force agree on 378 vectors (189 ± pairs); all 189 certificates valid; min D^2 = 7 (120 vectors); H = all 1614 Voronoi-relevant vectors. | PASS |
| Global lrs enumeration on the 1614 inequalities | `lrs/` (lrslib 7.1, GMP, 1 core, no symmetry): vertices=12210822, rays=0, bases=22,629,480, 384 min CPU; converted with `lrs/lrs2canon.py` | PASS; set identical to the Delaunay set and the producer set (sha256 of sorted canonical list 711ca235… for all three) |
| SOTA (Sonnet agent) | `sota/SOTA2.md`: ivaleo/Chromatic HEAD 68ea930 (2026-09-16), RESULTS.md:35 "Кандидаты без доверенного сертификата: 21609" (float margin 4.8e-4); 45619 proven; Decomposition.ai unreachable; nothing <= 21609 found elsewhere. | see issue 1 |

## What a human referee should read first

1. `review2/SPEC_fixed.md` §1–3 (one page): colouring lemma, the polytope bound, the completeness lemma, separation. That is all the mathematics.
2. The completeness of the vertex list. It holds in two independent ways:
   - (a) the producers' adjacency closure (`verify2/complete_check2.py`) plus vertex checks (`verify2/verify_direct.py`);
   - (b) the Delaunay enumeration with the volume identity (`review2/delaunay/deltile.py`, rechecked exactly by `review2/delcheck/`).
   For (b) a referee only has to accept that the cells listed are genuine Delaunay cells (checked exactly per cell) and distinct mod L, and that their volumes sum to the covolume.
3. `dcert_21609.json` with any independent script (five lines per entry, FORMATS.md part 2), plus completeness of the short-vector enumeration of G10 (|v|^2 < 28: 189 pairs).
4. Issue 1 (SOTA) before quoting any gain.

## Commands run by the lead (verbatim; from /home/user/idea-loop unless noted)

- `git fetch origin main cloud-prestige-geo`; `git show origin/main:missions/next3.md`; `git fetch origin cloud-review`; `git show origin/main:missions/lean-review.md`; `git checkout -b cloud-review2 origin/cloud-prestige-geo`
- `pip install -q python-flint sympy numpy scipy gmpy2 pplpy PyNormaliz`; `apt-get install -y lrslib`
- `python3 review2/lrs/mk_ine.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.covrad.json review2/lrs/L10P.ine` (1614 rows, den 1600; facet list identical to L10_21609.facets.json, checked with cmp)
- in review2/: `nohup bash -c 'ulimit -v 8000000; time timeout 52000 nice -n 5 lrs lrs/L10P.ine big/L10P.ext' > lrs/lrs_run.log 2>&1 &`
- in review2/delaunay/: `python3 deltile.py ../../prestige-geo/chrom/covrad/out/E8.covrad.json ../big/del_E8 1 4.2` (after fixing three bugs found on the first runs: an fmpq conversion, a misread return value of flint `nullspace` (it returns the nullity), and a per-coordinate random coefficient in the start-cell normal)
- `nohup python3 deltile.py ../../prestige-geo/chrom/covrad/outL9/lattice_L9.covrad.json ../big/del_L9 1 33/5 > ../big/del_L9.out 2>&1 &`
- inline Python building `W_21609.json` (w on the Z[w]-basis) and checking W^T G W = G, det W = 1; 8634 short vectors |v|^2 <= 36/5
- `nohup python3 deltile.py ../../prestige-geo/chrom/lattice_21609.json ../big/del_L10 2 36/5 W_21609.json > ../big/del_L10.out 2>&1 &`
- `python3 gen_vertices.py ../big/del_E8/classes.pkl ../../prestige-geo/chrom/covrad/out/E8.covrad.json ../big/del_E8/vor.txt`, `LC_ALL=C sort -u`, `python3 canon.py ../../prestige-geo/chrom/covrad/out/E8.vertices.txt.xz | LC_ALL=C sort -u`, `cmp` (and the same for L9 with `outL9/lattice_L9.vertices.txt.xz`, for L10 with `big/bfs/vertices.txt` and `big/bfs4/vertices.txt`)
- `python3 gen_vertices.py ../big/del_L10/classes.pkl ../../prestige-geo/chrom/lattice_21609.json ../big/del_L10/vor.txt`; `LC_ALL=C sort -u -S 3G ../big/del_L10/vor.txt > ../big/del_L10/vor.s`; `sha256sum`
- from prestige-geo/chrom: `pgrep -f bfs_vertices.py || (nohup python3 verify/bfs_vertices.py covrad/outL10_21609/L10_21609.facets.json /home/user/idea-loop/review2/big/bfs4 4 > /home/user/idea-loop/review2/rerun/bfs4.log 2>&1 &)`; `sha256sum big/bfs4/vertices.txt`
- `sed -n 60,147p verify/bfs_vertices.py` (to see whether the output order is deterministic for a fixed W)
- `python3 lrs/lrs2canon.py big/L10P.ext | LC_ALL=C sort -u -S 3G > big/lrs.s; wc -l big/lrs.s; sha256sum big/lrs.s; cmp big/lrs.s big/del_L10/vor.s`
- waits with `timeout N bash -c 'until grep -q … ; do sleep …; done'`; git add/commit/push to `cloud-review2` only.

## Deviations and skipped items

- **No Fable anywhere.** Subagents: Sonnet at effort medium (BFS rerun, SOTA), Opus at effort high (code + separation check, recheck of my Delaunay tool). Every subagent got the "follow as worded / report deviations and commands" rule, plus no commits, nothing outward, and no edits to prestige-geo/. Their commands are in their own reports (`rerun/RERUN.md`, `codecheck/CODECHECK.md`, `delcheck/DELCHECK.md`, `sota/SOTA2.md`).
- **More than one heavy job ran at a time.** The machine has only 4 cores. Load was about 5–7 for several hours (lrs, the 2-worker BFS, the 2-worker Delaunay run and one agent job together).
- The rerun agent's sha256 did not match, because its W=2 run writes lines in a different order. I added the W=4 rerun myself (not in the agent's brief) to settle this. It matched.
- The delcheck agent reported PyNormaliz as not installed, although my own import test after pip succeeded (probably a difference in interpreter flags or environment). It used its own triangulation instead, which is more independent anyway.
- No full PPL-free closure check over all 12.2M vertices (the code check sampled 13,020 vertices). Two global checks take its place: the Delaunay enumeration and lrs.
- I committed agents' files while they were still running (intermediate drafts went into the branch history; the final versions are in the working tree and the last commit).
- `prestige-geo/` was not edited. The SPEC fixes are in `review2/SPEC_fixed.md`.
