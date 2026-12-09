# Independent verification of W(r,3) lower-bound witnesses

Checker: `vdw_check.py` (written from scratch; no existing repo checker was opened).
- Method A: pure Python, per-colour sets of positions; for every a in a class and every d >= 1 with a+2d <= n, tests membership of a+d and a+2d.
- Method B: numpy (int16 array); for each d = 1..floor((n-1)/2), vector test col[a]==col[a+d]==col[a+2d].
- Shared parser: header must be `n r` followed by exactly r tokens `3`; body whitespace removed; length must equal n; chars 0-9a-z only; every colour < r.

| file | n | r | method A | method B | notes |
|---|---|---|---|---|---|
| records/W_15_3_n4091.txt | 4091 | 15 | PASS | PASS | 15 colours used |
| records/W_16_3_n4091.txt | 4091 | 16 | PASS | PASS | 16 colours used |
| records/W_17_3_n4091.txt | 4091 | 17 | PASS | PASS | 17 colours used |
| records/W_14_3_n2717.txt | 2717 | 14 | PASS | PASS | 14 colours used |
| records/W_11_3_n1217.txt | 1217 | 11 | PASS | PASS | 11 colours used |
| records/W_15_3_n4090.txt | 4090 | 15 | PASS | PASS | 15 colours used (0-e); positions 1..4090 ARE the same length-2045 block written twice |
| records/W_16_3_n4090.txt | 4090 | 16 | PASS | PASS | 16 colours used (0-f); positions 1..4090 ARE the same length-2045 block written twice |
| focus/cands/W_19_3_n6986_ext.txt | 6986 | 19 | PASS | PASS | 19 colours used |

## Self-tests (all behaved as expected)
| test file (selftest/) | expected | method A | method B |
|---|---|---|---|
| tiny_valid.txt (n=8, r=2, 00110011) | valid | PASS | PASS |
| tiny_invalid_n9.txt (001100110) | reject | AP c=0 a=1 d=4 | AP c=0 a=1 d=4 |
| tiny_invalid_ap.txt (01010) | reject | AP c=0 a=1 d=2 | AP c=0 a=1 d=2 |
| corrupt_ap.txt (W_15 n4091, pos 46 d->0) | reject | AP c=0 a=45 d=1 | AP c=0 a=45 d=1 |
| corrupt_ap_bigd.txt (W_15 n4091, pos 2580 e->2, makes 1080/2580/4080) | reject | AP c=2 a=516 d=1032 | AP c=2 a=2538 d=21 |
| corrupt_colour_r.txt (W_15 n4091, pos 2046 -> 'f' = 15) | reject | FORMAT FAIL colour 15 >= r | FORMAT FAIL colour 15 >= r |
| corrupt_len.txt (W_15 n4091, last char dropped) | reject | FORMAT FAIL length 4090 != 4091 | FORMAT FAIL length 4090 != 4091 |

In the big-d corruption the two methods report different APs, but both contain the changed position 2580 (516,1548,2580 and 2538,2559,2580), so both are real.
