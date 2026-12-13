# vdw: van der Waerden colourings, W(r,3) > n

**New records, 2026-12-13.** `records/W_16_3_n4156.txt`, `records/W_17_3_n4282.txt`, `records/W_23_3_n12291.txt` and `products/W_24_3_n12468_prod16.txt` beat the best known values (Lodha 4137, 4271; Schubr 12275; 3 x 4137 = 12411). They come from a full-sequence local search with weighted progressions; code, run log and checks are in `code/vdw16/`. The correction below is kept as history; its statement that only r = 15 is best known is superseded.

**Correction, 2026-12-12.** The earlier claims that these colourings beat the best known values, and that W(23,3) and W(24,3) had no published values, no longer hold. Other groups (Lodha, Schubr, Horton; see arXiv:2611.41715v2) posted long W(r,3) colourings in the same weeks. Only W(15,3) > 4091 is the best known value (one more than Lodha's 4090); W(14,3) > 2717 ties Schubr's 2717; r = 11, 16, 17, 23 and 24 are below the best known values (see the table in the top-level `README.md`). The "previous best" values in this folder (`previous/`, the Caveats below) and all comparisons in `REPORT_focus.md` are out of date.

A witness for W(r,3) > n is a colouring of 1..n with r colours with no monochromatic 3-term arithmetic progression a, a+d, a+2d (d >= 1).
File format: line 1 `n r 3 3 ... 3`, line 2 the colours of 1..n, one character each (0-9, a-z).

Source: branch `cloud-prestige-combo` of the private working repo, commit `d465c34be529da233bf49b34544b6ff2c3b16e60` (paths `prestige-combo/records`, `prestige-combo/verify`, `prestige-combo/focus/...`).

| Path | What | Source path in that commit |
|---|---|---|
| `records/W_{11,14,15,16,17}_3_n{1217,2717,4091,4113,4222}.txt` | the five main results | `prestige-combo/records/` |
| `records/` (other `W_*_3_*.txt`) | earlier and intermediate colourings (for example the 4090 bases) | same |
| `products/W_23_3_n12273_prod15.txt`, `W_24_3_n12339_prod16.txt` | p=3 product corollaries of the 15- and 16-colourings | `prestige-combo/focus/cands/` |
| `previous/pub_W_*.txt` | witnesses of the previous best values (2389, 2461, 2776, 3237, 3602, 3620) as stored by the working repo | `prestige-combo/focus/cands/` |
| `verify/vdw_verify.py` | checker 1: per-colour bitmasks | `prestige-combo/verify/` |
| `verify/vdw_verify_indep.py` | checker 2: numpy, per difference | `prestige-combo/verify/` |
| `verify/vdw_check.py`, `verify/RESULT.md` | checker 3, written by a separate agent, with its self-test report | `prestige-combo/focus/opusverify/` |
| `verify/tests/` | small valid and invalid files (negative controls) | `prestige-combo/verify/tests/` |
| `code/` | construction scripts: product rule, scans, orbit tabu, spare-colour extension | `prestige-combo/focus/` |
| `REPORT_focus.md` | the run report: method, what worked, what died, commands | `prestige-combo/focus/REPORT_focus.md` (one personal name replaced by "the author") |

Not copied: the rest of the branch (search logs, scouting notes, other targets, the W(9,4) and covering-design records).

## Method in one paragraph
A cyclic 15-colouring of Z_2045 = Z_5 x Z_409, constant on the orbits of the order-34 multiplier subgroup of Z_409^* (65 orbit variables), with no monochromatic 3-AP mod 2045, written out twice, gives 4090 (+1 by end extension: 4091). For 16 and 17 colours the colouring continues periodically past 2 x 2045 and one or two spare colours break the only bad triples (4113, 4222). Full details and commands are in `REPORT_focus.md`.

## Verify
`python3 -I verify/vdw_verify.py records/W_15_3_n4091.txt` prints `VALID: witness for w(15; 3,...,3) >= 4092`, which is W(15,3) > 4091. Run the same file through `verify/vdw_verify_indep.py` and `verify/vdw_check.py`.

## Caveats
"Previous best" is the best value found on GitHub on 2026-12-05 (the verification repo was re-cloned at 6f26072, 28 Nov 2026). The W(11,3) 1193 and W(17,3) 3620 values are the 5 Dec readings of the Mouhib GitHub data and were not re-fetched. W(23,3), W(24,3): the comparison numbers 8328 and 9711 used at the time (three times the then-known 15- and 16-colour values, by the same product rule) are out of date. Best values known on 2026-12-12: W(23,3) > 12275 (Schubr, Zenodo 10.5281/zenodo.25103543) and W(24,3) > 12411 (the product rule applied to Lodha's W(16,3) > 4137, stated in Schubr v11); both are above ours.
