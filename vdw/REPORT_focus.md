# Focus 12-06 (run vdw, Opus lead) - final, 12-07 __TIME__ PT

**Verdict: three large verified gains over the published best, all from one new object. W(15,3) > 4091 (+47.4% over 2776),
W(16,3) > 4113 (+27.1% over 3237), W(17,3) > 4222 (+16.6% over 3620).** The object is a cyclic 15-colouring of Z_2045 = Z_5 x Z_409,
constant on the orbits of the order-34 multiplier subgroup of Z_409^* (65 orbit variables: a 5 x 13 table of Z_5 residue x {0, 12 cosets}),
with no monochromatic 3-AP mod 2045, written out twice. For 16 and 17 colours, a periodic extension past 2 x 2045 with 1 or 2 spare colours.
Every record file passed both repository checkers, and an independent Opus agent's own two checkers (self-tested on corrupted copies) also PASS.
Not beaten: W(13,3), W(12,3), k=4 cells. Nothing was submitted, posted or sent anywhere; only commits and pushes to this branch.

| cell | SOTA (source) | ours (file in records/) | abs gain | % = (ours - SOTA)/SOTA |
|---|---|---|---|---|
| W(15,3) | 2776 (Roldan-Pensado/Raggi/Garibay Table 2; mraggi/sidon-ramsey-verification @ 6f26072, vdw/certificates.json) | **4091** (W_15_3_n4091.txt) | +1315 | **+47.4%** |
| W(16,3) | 3237 (same) | **4113** (W_16_3_n4113.txt) | +876 | **+27.1%** |
| W(17,3) | 3620 (Mouhib GitHub; paper 3602) | **4222** (W_17_3_n4222.txt) | +602 | **+16.6%** (+17.2% vs 3602) |
| W(14,3) | 2461 (same repo) | 2717 (W_14_3_n2717.txt) | +256 | +10.4% |
| W(11,3) | 1193 (Mouhib) | 1217 (W_11_3_n1217.txt) | +24 | +2.0% |
| W(13,3) | 2389 | 2328 (Heule's 12-colouring) | - | not beaten |
| W(18,3), W(19,3), W(20,3) | no published value in the repo; implied by published cells via the p=3 product W(r,3) > 3 (W(floor(2r/3),3) - 1): 6984, 6984, 7167 | 6984, 6986, 7167 (focus/cands/) | 0, +2, 0 | ~0% |
| W(6,4), W(7,4), W(8,4) | 9778, 10844, 14503 (leaps-in-bounds registry, 5 Dec) | none above | - | not beaten |

SOTA confirmation today: the verification repo was re-cloned (6f26072, 28 Nov 2026) and its colourings re-verified; arXiv was not reachable,
so the paper's Table 2 numbers come from the author's brief and the repo. W(11,3) 1193 and W(17,3) 3620 are the 5 Dec Mouhib GitHub readings (not re-fetched).
Corollaries (no published value to compare): the p=3 product of the new colourings gives W(23,3) > 12273 and W(24,3) > 12339.

## What worked
1. Wide, cheap colour-fixing scans right above the records, in ascending N (`focus/scan4b.py`, ~1 to 5 s per cell). For r=16 only 15 distinct N in
   [1900, 2100] had ever been tried. The scan hit N = 2045 = 5 x 409 (h = 34, V = 65) for 16 colours at 02:20 PT.
2. Trying fewer colours on the hit cell: 15 colours solved in ~1000 tabu iterations (`focus/deep409.py`). 14 colours: floor 7 to 12 violated orbits.
3. Spare-colour periodic extension (`focus/spare2.c`, `focus/spare_build.py`). The periodic colouring of [0, 2N+t) has monochromatic 3-APs only
   with d = N. Recolour one point of each (x, x+N, x+2N), x < t, with s spare colours, each spare class 3-AP-free. This is a 3s-class
   colouring of [0,t): s=1 gives t=22 (cap: t=23..26 fail), s=2 gives t=132. Result: 16 colours 4090 -> 4112, 17 colours 4091 -> 4222.
   A hybrid tabu with all colours free in the three blocks (`focus/hyb.c`) added +1 for r=16 (4113).
4. Independent verification by an Opus agent writing its own checkers (`focus/opusverify/RESULT.md`).

## What died (details and numbers in dead.md)
- Colour-shift equivariant family for 3-APs (`focus/shifttabu.c`) and its exact DFS (`focus/shiftdfs.c`): richer than colour-fixing
  (r=12, N=1164 solves with V=84), but no solution above the records for r = 12, 13, 16, 17; many small cells proven UNSAT.
- p=409 with q = 6..15 rows; other "12-coset" primes (421, 433, ...); the cyclotomic-zero filter; deep seed sweeps on near-misses
  (2454: floor 4; 2811 = 3 x 937: floor 5; 3027: floor 6; r=14 cells: floors 5 to 7); large V (>= 250): bests 34 to 63.
- Palette products: the Z_27 cover (would give W(17,3) > 4590) is excluded in the paper; colours shared by all three residue
  classes of a Z_3 product cost ~1500 cross-APs each. Longest clean windows of periodic near-misses: 128 and 332.
- MIS-cover exact solver (`focus/miscover.c`): too weak without symmetry handling.
- k=4 (line 4, from 10:15 PT): orbit tabu for 4-APs (`focus/k4/orb4.c`, colour-fixing; `orb4s.c`, colour-shift; witness length 3N) and exact
  solvers (`exact4.c`, `exact4s.c`, checked on known-SAT cells; reproduce Rabung's power-residue colouring of Z_349). Colour-fixing reaches
  N=203 for r=4 (Rabung N=349) and N=751 for r=5 (2253 vs 2254). Scans above W(6,4), W(7,4), W(8,4): near-misses 1 to 3 at small V, all proven
  UNSAT by the exact solver; __K4__

## What I did differently from the brief
- `pip install python-sat` was refused by the permission classifier, so no CDCL solver was used. I wrote my own exact DFS / cover solvers instead and did not retry the install by other routes.
- The Sonnet extension agent was cut off by two container restarts. SendMessage to resume it failed with classifier errors, so I ran the rest of its work (r=19/20) myself with its driver.
- Subagents: 2 in total. One Sonnet (medium) for end extension; one Opus (high) for the final independent verification. Never more than 2 at once. No Fable.
- The 2-hourly report sections were edited in place rather than stacked. Times in two of them were approximate; this final section replaces them.
- Line 4 (k=4) was started at 10:15 PT, once lines 1 to 3 had stalled. The brief allows that only when they stall, and they had.

## Commands (all from prestige-combo/)
- Verify: `python3 verify/vdw_verify.py FILE; python3 verify/vdw_verify_indep.py FILE`; independent: `python3 focus/opusverify/vdw_check.py FILE`.
- Build: `gcc -O3 -march=native -o vdw3/src/orbtabu vdw3/src/orbtabu.c; cd focus; gcc -O3 -o shifttabu shifttabu.c; gcc -O3 -o spare2 spare2.c; gcc -O3 -o hyb hyb.c`.
- Rebuild W(16,3) > 4090 / W(15,3) > 4090: `cd focus; ASC=1 python3 scan4b.py 16 2021 2150 2 40 4 60 300 400000 2 2 n16b` (hit at m=2045, gen 1486)
  and `python3 deep409.py 15 409 5 17,24,34,51,68 600000 2 1 6 p409r15b`; directly: `./shifttabu 2045 15 1 1000000 2 1486:0`.
- Spare extension: `./spare2 2 200 300000 23 cands/spare_s2_g23.txt 127; python3 spare_build.py ../records/W_15_3_n4090.txt cands/spare_s2_g23.txt 2 OUT`
  (r=17, 4222); `./spare2 1 60 200000 1 cands/spare_s1.txt` then the same build with s=1 (r=16, 4112); `./hyb ../records/W_15_3_n4090.txt 16 ../records/W_16_3_n4112.txt 22 120 300000 1 OUT` (4113).
- Products r >= 18: `python3 focus/product.py BASE r OUT`.
- k=4: `cd focus/k4; ASC=1 python3 scan5k.py 7 3615 7400 1 20 2 60 7 100000 2 1 ks7; python3 exdrv_s.py logs/ks7.log 40 6 50000000`.

## To continue
1. r=14: the only cell where 15 colours sit on Z_2045 but 14 do not; a CDCL solver on the V=65 cell (or its colour-shift variants) would settle it.
2. More "magic" primes: the Z_5 x Z_409 hit was found by brute-force scanning; nothing nearby predicts it (cyclotomic counts did not).
3. Spare extension is capped near t ~ W(3s,3); the next gain for 16, 17 colours needs a larger cyclic base.

---

