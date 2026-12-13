# vdw16 report (run 2026-12-13, cloud)

**Verdict: new records, yes. W(16,3) > 4156 (Lodha: 4137) and W(17,3) > 4282 (Lodha: 4271).
Secondary: W(23,3) > 12291 (Schubr: 12275), found directly. W(14,3) not improved (2717). By the product lemma, W(24,3) > 12468 = 3 x 4156.**
Caveat: Lodha's paper could not be read (Zenodo blocked), so his length convention is taken from the mission text, not checked.
Run 00:10-11:45 UTC on 4 cores. All lengths count colourings of 1..n ("W(r,3) > n" = an r-colouring of n integers with no monochromatic 3-AP).
Files: found/W_16_3_n4156.txt, found/W_17_3_n4282.txt, found/W_23_3_n12291.txt, found/W_24_3_n12468.txt (and the intermediate ones).
Every file in found/ (25 files) passed four checkers (VERIFY.txt): our new O(n^2) brute force (code/bfcheck.py) and math-bounds-2026's
vdw/verify/vdw_verify.py, vdw_verify_indep.py and vdw_check.py.

## Best lengths per r and method
| r | best known before (12-12) | method | best length this run |
|---|---|---|---|
| 16 | 4137 (Lodha) | cyclic scan, all cyclic subgroups of (Z/m)^*, m = 2069..2160 | none (floor 12 violated orbits) |
| 16 | | SAT windows on the Z_2045 15-colour base (1 spare colour) | 4113 (4114 UNSAT, windows up to 80) |
| 16 | | full-sequence tabu, unweighted (fulltabu) | 4130 |
| 16 | | full-sequence tabu, weighted (ftw / ftw3 / ftw4) | **4156** |
| 16 | | r=16 from the 17-colouring 4275 by merging 2 colours, then ftw4 | 4156 with 1 violated AP (not solved) |
| 17 | 4271 (Lodha) | ftw from our 4222 (old 15-colour + 2 spare lineage) | 4270 |
| 17 | | LNS + SAT (lns.py) from 4270 | 4271 (4272 UNSAT in neighbourhoods up to 1052 free points) |
| 17 | | ftw3/ftw4 from other Z_2045 bases (variants, seed 2, seed 3) | 4267, 4248 |
| 17 | | ftw4 from our 16-colourings (4150: 4270; 4155: 4275) + short restarts (loop7/loop8) | **4282** |
| 17 | | fixed-length repair of a near-cyclic Z_2167 window (6559 violations) | no (3507 conflicted points after 1M its) |
| 23 | 12275 (Schubr) | ftw3 / ftw4 grown from our product 12273 | **12291** |
| 24 | 12411 implied by Lodha's 4137 (3 x 4137); 9750 posted directly (Schubr) | product lemma on our 16-colouring | **12468** (direct growth from the product: no step) |
| 14 | 2717 (Schubr; ours 2717) | ftw, ftw2 (+LNS), ftw4 (+truncation) from 2717 | 2717 (2718 never solved) |
| 15 | 4091 (ours) | ftw3 / ftw4 from 4091 | 4091 (4092 never solved; would have given r=23 by product) |

## What worked
1. **Full-sequence local search with weighted APs (breakout).** Every position of [0,L) is free. For each position p and colour c the
   search keeps the weighted number of monochromatic APs that p would close with colour c, updated in O(L) per move. Each step takes the best
   non-tabu move; at a local minimum the weights of all violated APs go up by 1. The length grows one point at a time: the new point gets the
   colour of the position 2045 earlier (periodic continuation), or a random colour; odd seeds add points alternately at the front and the back.
   From our 4113 (r=16) the unweighted version (code/fulltabu.c) reached 4130, and the weighted one (code/ftw.c) reached 4140 in about 2 minutes, then 4150.
   In hard steps the weights blew up (3 million bumped APs, thousands of real violations), so code/ftw3.c halves all extra weights every K bumps.
2. **LNS + SAT (code/lns.py).** Add a point, free its blockers (all q, s with {p,q,s} an AP and c(q)=c(s)) plus a random sample of
   second-level blockers (about 250 to 1000 free points), and let CaDiCaL 1.9.5 (pysat) recolour them with everything else fixed. This took
   r=17 from 4270 to 4271. Growing r=17 from our 16-colourings (17th colour free) instead of from the old 4222 lineage: 4270 from the 4150, and 4272 (04:08 UTC), then 4275, from the 4155.
3. **Short restarts.** ftw4 restarted from the current best every 1.5M iterations (loop7/loop8, a shared pool per r) did better than
   5M to 30M runs with LNS and repair between them: r=17 went from 4276 to 4282 in about 15 minutes. The successful runs used tenure base 5, decay every 2000 bumps, and growth at the back only.
   The single violated AP left in near-solutions was a difference-2045 triple (185, 2230, 4275), so the period-2045 structure is still what limits growth.
4. **r=23 directly.** ftw3 grown from our product colouring of length 12273 (3 x 4091) reached 12286 in about a minute.

## What did not work
- Cyclic Z_m colourings with m >= 2069 for r=16 (all cyclic multiplier subgroups of (Z/m)^*, colour-fixing, V <= 300, code/subscan.py):
  floors 12 to 26, no solution (about 80 cells, then stopped in favour of the full-sequence search).
- SAT on windows around the three blocks of the periodic Z_2045 base (code/satext.py): with the 15-colour base, t=23 (4113) is SAT and
  t=24 is UNSAT even with windows of 80 on each side; with the 16-colour cyclic base, t=5 is UNSAT. These bases are rigid.
- SAT repair of the best near-solutions (one violated AP) at the stall lengths: UNSAT for neighbourhoods up to about 2300 free points.
- r=14 (from 2717) and r=15 (from 4091): no growth; every step L+1 stalls with one violated AP (r=14 also with the tuned short restarts, about 150 restarts).
- After 07:30 nothing improved: r=16 stayed at 4156 (06:12), r=17 at 4282 (05:27), r=23 at 12291 (06:41). Fresh lineages with the tuned settings reached 4153 (r=16, from the 15-colouring 4091) and 4275 (r=17, from the 16-colouring 4156) and stopped there. So the period-2045 family seems to cap at about 4156 (r=16) and 4282 (r=17) under this search.
- r=24 directly from its product colouring: no step (the product with 3 x 16 = 48 = 2 x 24 colours is tight).

## Deviations from the mission
- **Lodha's archive was not read.** zenodo.org is blocked by this session's network policy (curl: proxy 403; WebFetch: host not resolved).
  I did not retry or route around the block. So the guess about Lodha's method in the log is a guess.
  The methods here are our own; nothing was taken from his code.
- "Commit at least every hour": commits were made at each new result and hourly log commits otherwise (see git log).
- One run (n17a) was killed by mistake by a broad `pkill -x ftw3` and was restarted (n17b/n17c).
- The secondary target r=23 was run directly (ftw from the product), as the mission allows; r=24 is only a product corollary (not a stated target).
- Times in LOG.md are approximate (a few minutes). The first entries, written before I had checked the clock, were corrected later in the run.
- The spare-colour extension of Lodha's period-2045 colouring and the end extension of his 4137/4271 colourings were not possible (no files).
  The spare-colour route on our base was checked by SAT and is capped near 4113 (above).
- The product r=24 files are written with code/product.py (copied from math-bounds-2026), not a new construction.

## Commands
All from `vdw16/code/` unless noted. R=/home/user/math-bounds-2026/vdw/records.
- Setup: `git clone https://github.com/RyanFDing/idea-loop` (existing clone used), `git checkout -b cloud-vdw16`; `pip install python-sat` (1.9.dev27, CaDiCaL 1.9.5);
  `curl -sS -L https://zenodo.org/api/records/25082920` (proxy 403) and WebFetch https://zenodo.org/records/25082920 (host not resolved): Lodha's archive unavailable.
  Old tools: `git archive origin/cloud-prestige-combo prestige-combo/focus prestige-combo/vdw3/src | tar -x -C /home/user/w` (shifttabu.c, spare2.c, hyb.c, logs).
- Build: `gcc -O3 -march=native -o shifttabu shifttabu.c; gcc -O3 -march=native -o fulltabu fulltabu.c; ... ftw ftw.c; ... ftw2 ftw2.c; ... ftw2n ftw2.c (with near dump); ... ftw3 ftw3.c; ... ftw4 ftw4.c`.
- Cyclic scan: `python3 subscan.py 16 2069 2160 30 300 300000 2 2 s16 W 3` (W=0,1,2; stopped early).
- SAT windows: `python3 satext.py $R/W_15_3_n4090.txt 2045 16 $((4090+t)) "0:t+w,N-w:N+t+w,2*N-w:L"` for t=22..28, w=0,30,80; same with W_16_3_n4090.txt, t=1..20, w=0,40,120.
- Full-sequence search: `./fulltabu $R/W_16_3_n4113.txt 16 4140 300000 1 ../logs/ft16a 2045` (-> 4129); `./ftw ../found/W_16_3_n4130.txt 16 4140 3000000 5 ../logs/ftwt 2045` (-> 4140);
  `./ftw ../found/W_16_3_n4140.txt 16 4400 20000000 11 ../logs/w16a 2045` (-> 4150); `./ftw $R/W_17_3_n4222.txt 17 4500 20000000 1 ../logs/w17a 2045` (-> 4263).
- Drivers (restart from the current best with a new seed): `./loop.sh r START TAG P PRE ITERS SEED0`, `./loop2.sh`, `./loop3.sh`, `./loop4.sh`, `./loop5.sh`, `./loop6.sh r START TAG P ITERS SEED0`, e.g.
  `./loop6.sh 17 ../found/W_16_3_n4155.txt T17 2045 5000000 1` (-> 4272 at 04:08, 4275 at 04:17), `./loop6.sh 16 ../cands/P16_n4155.txt R16 2045 5000000 2`,
  `./loop6.sh 23 ../found/W_23_3_n12288.txt U23 0 5000000 1`.
- LNS+SAT: `python3 lns.py ../logs/L17_s100_best.txt 17 4280 1 OUT 0,300,800 100000` (4270 -> 4271); repair: `python3 repair.py NEAR r seed OUT 0,500,1500 200000`.
- r=23: `./ftw3 /home/user/math-bounds-2026/vdw/products/W_23_3_n12273_prod15.txt 23 12400 20000000 1 ../logs/r23a 0 0 10 1000000 500` (-> 12288).
- r=24: `python3 product.py ../found/W_16_3_nN.txt 24 ../found/W_24_3_n3N.txt`; direct growth `./ftw3 ../found/W_24_3_n12450.txt 24 12600 20000000 1 ../logs/r24a 0 0 10 1000000 500` (no step).
- Bases: `./shifttabu 2045 15 SD 400000 3 G:0` for G in 326, 64, 69, 1044, 226 and SD=1..6; `python3 variants.py ../bases/B15_g326_s1.txt 16 20 40 1 15`.
- Near-cyclic r=17: `DUMP=1 ./shifttabu 2167 17 3 1000000 2 1310:0`, then `./ftw4 ../bases/N17_m2167_L4272.txt 17 4400 30000000 1 ../logs/n17c 2167 0 10 1000000 500`.
- Short restarts: `./loop7.sh 17 ../found/W_17_3_n4276.txt A17 2045 1500000 1001`; shared pool `FIX="0 5 2000" ./loop8.sh 17 ../pool/r17_n4282.txt F17 2045 1500000 9101` (also r=16 G16/I16/J16b, r=23 H23, r=14 M14b);
  separate lineages `PT=b FIX="0 5 2000" ./loop9.sh 17 ../found/W_16_3_n4156.txt K17b 2045 1500000 11001` and `... loop9.sh 16 $R/../records/W_15_3_n4091.txt L16b ...`.
- r=16 from r=17 by merging colours: inline Python (merge colours 15 and 16 of W_17_3_n4275, window 4156 at offset 74) -> bases/M16_from17_W4156.txt; `./ftw4 ../bases/M16_from17_W4156.txt 16 4300 10000000 1 ../logs/m16a 2045 0 10 1000000 500`; `python3 repair.py ../logs/m16a_near.txt 16 1 ../logs/m16a_rep.txt 0,500,1500 200000`.
- Harvest/verify at the end: `code/harvest.sh` (copies pool bests to found/, makes the r=24 product, runs verify_found.sh).
- Exact cyclic SAT: `python3 cycsat.py 2045 15 1486 200` (timed out).
- Verification: `code/verify_found.sh` (bfcheck.py, vdw_verify.py, vdw_verify_indep.py, vdw_check.py on every file in found/), output in VERIFY.txt.
- Git: commits on cloud-vdw16 at each new result; `git push -u origin cloud-vdw16`.
