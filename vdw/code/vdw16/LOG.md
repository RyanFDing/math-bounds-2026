# vdw16 log (run 2026-12-13, cloud)

Times UTC (approximate to a few minutes, from `date -u` checks).
- 00:10 start. Zenodo (Lodha archive) blocked by the session network policy (curl 403, WebFetch ENOTFOUND): Lodha's paper/code NOT read.
- 00:15 subgroup scan (code/subscan.py): all cyclic multiplier subgroups H=<g> of (Z/m)^*, colour-fixing, r=16, m=2069..2160, V<=300, tabu (shifttabu). Floors: 12 (m=2105, V=39/65), 14 (2077, 2131, 2159), 26 (2073). No solution.
- 00:20 SAT window extension (code/satext.py, CaDiCaL 1.9.5 via pysat): periodic Z_2045 15-col base + free windows of width w around the 3 blocks, r=16.
  t=23 (4113) SAT; t=24,26,28 UNSAT for w=30 and w=80. 16-col Z_2045 base: t=1 SAT, t=5 UNSAT (w up to 120). Capped.
- 00:25 full-sequence tabu (code/fulltabu.c, every position free): from our 4113 -> 4129 -> 4130 (r=16); plateau at 1 conflict at 4131.
- 00:28 full-sequence tabu with AP weights / breakout (code/ftw.c): from 4130 -> **4140** (r=16) in ~2 min. Verified (bfcheck, vdw_verify, vdw_verify_indep, vdw_check).

## Best lengths per method
| r | method | best |
|---|---|---|
| 16 | cyclic subgroup scan m>=2069 | none (floor 12) |
| 16 | SAT windows on Z_2045 base | 4113 (4114 UNSAT for w<=80) |
| 16 | full tabu (unweighted) | 4130 |
| 16 | full tabu, weighted (ftw) | 4140 |
- 00:30 ftw runs (r=16 x2, r=17 from 4222, r=14 from 2717): r=16 4150, r=17 4263 by 00:33. r=24 products 3x4140=12420, 3x4150=12450 (code/product.py) verified.
- 00:35 restart driver code/loop.sh (new seed from current best when a 20M-iteration step fails). r=17: 4270 by 00:45. r=14: 2718 failed (20M its).
- 00:46 ftw2.c (sparse weights; same trajectory as ftw on a test, ~10% faster). loop2.sh: ftw2, odd seeds grow at both ends, tenure base 10/5/20. Runs M16 (from 4150), M15 (from 4091), M14 (from 2717); L17 continues with loop.sh.
- 00:58 code/lns.py (LNS + SAT: add a point, free its blockers + random 2nd-level blockers, CaDiCaL): r=17 4270 -> **4271** (ties Lodha), 4272 UNSAT in neighbourhoods up to 1052 free points (back and front). Verified.
- 01:10 loop3.sh (lns growth, ftw2n with near-solution dump, SAT repair). All stuck (r=14 2717, r=15 4091, r=16 4150, r=17 4271); SAT repair of 1-AP near-solutions UNSAT up to 2271 free points.
- 01:20 found weight blow-up in hard steps (3.1M bumped APs, 3721 real violations after 5M its). ftw3.c: halve all extra weights every K bumps. 4130->4140 test: 93k its (ftw2: 330k).
- 01:25 loop4.sh (ftw3, K cycling 500/200/2000): J17 (from 4271), J16 (from 4150), J15 (from 4091), K17 (r=17 grown from our 16-col 4150: LNS 4150 -> 4197 by 01:35).
- 01:36 r=23 grown directly from our product 12273 (ftw3, new points random): **12286** in ~1 min (> Schubr 12275). Verified by all 4 checkers.
- 01:36-02:10 r=23 run (ftw3 from product 12273): 12288, then stalled (20M its at 12289). r=24 from product 12450: no step (12451 failed, 20M its).
- 02:05 J16: 4153 (r=16). K17 (r=17 from our 16-col 4150): 4270, stalled. J17 (from 4271) and J15 (from 4091) stalled.
- 02:10 periodicity check: 4150 agrees with its 2045-shift on 1974/2105 positions; 4271 on 1882/2226; r=23 12286 on 341/10241.
- 02:15 other bases: shifttabu r=15 on Z_2045 with generators 326 (V=65): 6/6 seeds solve; 64 (V=63) floor 39; 69 (V=75) 34; 1044 (V=88) 68; 226 (V=90) 51.
  code/variants.py: SAT proxy t_max (1 spare, windows 20) over 40 variants c(u(x+a)): 22..24. Started V16 (r=16 from variant u=587,a=1210) and V17 (r=17 from seed-2 base), replacing J15, K17.
- 02:25 J16: **4154** (r=16). V16 (variant base): 4150. V17 (seed-2 base, r=17): 4256.
- 02:20 r=17 near-cyclic start: Z_2167 (V=88, gen 1310, 17 colours, tabu floor 9) window of length 4272 has 6559 violated APs; fixed-length ftw3 run started (n17a; killed by mistake at 02:45 by a pkill of all ftw3 processes, restarted as n17b with ftw4).
- 02:40 ftw4.c = ftw3 + incremental conflict list + O(nc^2) bump: about 1.5x the iteration rate. loop5.sh = loop4 with ftw4. Restarted P16 (from 4154), Q16 (from V16 4150), Q17 (from V17 4256).
- 02:55 code/cycsat.py (exact SAT on cyclic colour-fixing cells, symmetry breaking by first use): the known-SAT cell Z_2045 r=15 V=65 not solved in 200 s (tabu: <1 s). Dropped; not run on r=16/17 cells.
- 02:51 P16: **4155** (r=16). Q16: 4153. Q17: 4264 (03:10).
- 03:25 loop6.sh = loop5 + on even seeds restart from the best with 5..30 points cut at the front or back (code/trunc.py). R16 (from 4155) replaces P16.
- 03:35 n17b/n17c (fixed-length ftw4 from the Z_2167 window, 6559 violations): after 1M its still 3507 conflicted points (best 992). Dropped. S17: r=17 from a third base (seed-3 Z_2045 solution, variant u=1123, a=777), loop6. r=24 product 3x4155 = 12465.
- 03:48 T17: r=17 grown from our 16-col 4155 (loop6, 17th colour free). 04:08: **4272** (seed 2, ftw4), beating Lodha's 4271. Verified by all 4 checkers. Q17 (seed-2 base): 4267; S17 (third base): 4248.
- 04:17 T17: 4275 (r=17). U23 (loop6 from 12288, r=23): 12289. Q17 (stuck at 4267 since 03:45) replaced by X17: loop6 from 4275, seeds from 101.
- 04:30 r=16 from the 17-col 4275 by merging colours 15,16 (best window 4156 at offset 74: 629 violations): ftw4 10M its -> 1 violated AP, SAT repair UNSAT (<=2263 free). R16 stuck at 4155 since 02:51; replaced at 04:36 by Y14: r=14 loop6 from 2717 (P=1358).
- 04:56 X17 (5M its/step) replaced by Z17: loop6 from 4275 with 30M its/step, seeds from 201.
- 05:10 side test (ftw4 from 4275, 1.5M its, seeds 1-3, scratch): seed 3 solved **4276** (r=17). Near-solutions of seeds 1,2 at 4276 have their single violated AP at (185, 2230, 4275), difference 2045 = the period. T17 restarted from 4276 as T17b (seeds from 301).
- 05:15 loop7.sh: pure ftw4 restarts of 1.5M its from the current best (no LNS/repair; those took ~2/3 of loop6 cycles and had not helped for hours). A17 (r=17 from 4276), B16 (r=16 from 4155; replaces Y14, r=14 stuck at 2717 under every method).
- 05:14 A17: **4277** (r=17, seed 1016). 05:17 all four cores on loop7: A17, C17 (from 4277, seeds 5001+), B16 (r=16 from 4155), D23 (r=23 from 12289, P=0).
- 05:22 C17: **4278** (r=17, seed 5018). 05:25 loop8.sh: loop7 with a shared pool (vdw16/pool/r<r>_n*.txt; each restart starts from the longest). E17, F17 replace A17, C17.
- 05:27 E17: **4282** (r=17, seed 7010; +4 in one run). All successes since 05:14 used pre=0, tb=5, K=2000. 05:30 loop8 with FIX="0 5 2000": F17 (r=17), G16 (r=16 from 4155), H23 (r=23 from 12289); E17 keeps cycling parameters.
- 06:00 plateau (r=17 4282 since 05:27, r=16 4155). E17 replaced by I16 (r=16, loop8, cycling parameters).
- 06:12 I16: **4156** (r=16, seed 4028, pre 0 tb 5 K 2000). r=24 product 3 x 4156 = 12468. I16 replaced by J16b (FIX 0 5 4000).
- 06:41 H23: 12291 (r=23).
- 07:05 J16b replaced by K17b: fresh r=17 lineage from the 16-col 4156 (loop9 = loop8 with separate pool r17b_*, FIX 0 5 2000).
- 07:25 K17b (fresh r=17 from 16-col 4156): 4271 by 07:14, 4272 by 07:24. G16 (flat at 4156 since 06:12) replaced by L16b: fresh r=16 lineage from the 15-col 4091 (loop9, PT=b, FIX 0 5 2000).
- 08:35 status: r16 4156 (L16b lineage 4153), r17 4282 (K17b lineage 4275), r23 12291.
- 09:05 K17b stuck at 4275 (since 08:30) replaced by M14b: r=14 from 2717, loop8 FIX 0 5 2000, P=1358 (short restarts never tried for r=14).
- 09:42 no change (r14 2717, r16 4156, r17 4282, r23 12291); M14b ~60 restarts at 2718 without success.
- 10:42 no change.
- 11:42 stopped all searches. Final: r=16 4156, r=17 4282, r=23 12291, r=24 12468 (product), r=14 2717 (not improved). All 25 files in found/ pass the 4 checkers (VERIFY.txt).
