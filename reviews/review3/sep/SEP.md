VERDICT: PASS. The separation step and the colour count for chi(R^11) <= 115248 are confirmed by independent exact checks. Out of scope here: U >= diam(V)^2, which needs the L10 covering-radius certificate plus t2 (see "Scope").

Run: review3, sub-check "sep", 2026-12-10. All code in this folder is my own. It reads only these three files: `prestige-geo/chrom/d11/lattice_115248.json`, `d11/dcert_115248.json` and `lattice_28812.json`. I also read the specs `d11/SPEC11.md`, `FORMATS.md` and `SPEC.md`. I opened no producer or verifier `.py` file. Every decision uses exact arithmetic: Python `Fraction`, integer determinants, or int64/object integer arithmetic with an overflow guard. Floats appear only in printed approximations.

Files: `exactlib.py` (exact Gram-Schmidt, own LLL on a rational Gram, exact Fincke-Pohst, determinants, solves), `sep_check.py` (checks 1 to 5, 6a and 6c), `box_enum.py` (second, exhaustive count), `tight.py` (6b, exact upper bounds on D(v)^2). Logs: `sep_check.log`, `box_enum.log`, `tight_min.log`, `tight_all.log`. Results: `sep_results.json`, which includes the 253 vectors, one per sign pair.

## Check 1: G11 Gram, leading block, Schur complement
- What: G11 is symmetric and positive definite, its leading 10x10 block equals G10, and t2 is the exact Schur complement.
- How: all 11 leading minors computed exactly, plus the exact Gram-Schmidt (LDL) pivots. I solved G10 c = g exactly and set t2 = q - g.c.
- Result: G11 is symmetric and all minors are > 0, so it is PD. G10 is also symmetric PD. The leading block equals G10 exactly.
  - **t2 = 19/40**, which matches the file. c = (-1/60, -3/32, -11/160, -39/160, 9/160, -1/240, 131/480, -5/96, 23/60, 187/480), which matches `c_L10coords`.
  - det G11 = 48737056617/6553600000 and det G10 = 2565108243/163840000. Their ratio is 19/40 = t2, which is consistent.

## Check 2: dcert data and determinants
- What: the dcert gram and sub match the lattice file, and the determinants give the claimed index.
- Result:
  - The dcert gram equals the lattice gram as rationals. The strings differ in 46 entries only by format ("3" against "3/1").
  - The dcert sub is identical to the lattice sub, and all entries are integers.
  - **|det sub11| = 115248**. My own elimination and flint's `fmpz_mat.det` agree. This equals 4 * 28812, the dcert `index` and the lattice `index`.
  - **det sub10 = 28812**.
  - sub11 is exactly (the sub10 rows padded with 0) plus the row (0,...,0,4). Its rank is 11 (det != 0).

## Check 3: constants
- U = 69/10, Lw = 139/20, cutoff = 28.
- **Lw - U = 1/20 > 0.**
- cutoff - Lw - U = 283/20 >= 0.
- **(cutoff - Lw - U)^2 - 4 Lw U = 3361/400 (8.4025) >= 0.** So cutoff >= (sqrt Lw + sqrt U)^2, which is about 27.6999.
- 28 is the smallest integer cutoff these constants allow. Cutoff 27 fails (see 6c).

## Check 4: enumeration of all nonzero v in G11 with v.v < 28
I used four counts. Three use different reductions and orderings with exact Fincke-Pohst. The fourth is an exhaustive box count with no Fincke-Pohst at all. My Fincke-Pohst is exact: at each level the admissible z_i form an integer interval around the nearest integer to -c. I walk outwards from it with an exact rational test, so no float pruning is involved. Every found vector is re-checked exactly as v^T G11 v < 28 in L11 coordinates.
- **A:** my own exact LLL (delta = 99/100) on the rational Gram S G11 S^T, then exact Fincke-Pohst. **506 vectors**, 3313 nodes.
- **B:** flint `fmpz_mat.lll(rep='gram', gram='exact', delta=0.75)` on the scaled integer Gram (x 34560000). The transform is checked unimodular and the Gram is recomputed exactly. The basis order is reversed before exact Fincke-Pohst. **506 vectors**, 2517 nodes.
- **C:** layer decomposition with no reduction. Here v = (u, 4k) with u in G10 and v.v = |u + 4kc|^2_G10 + 16 k^2 t2, so only |k| <= 1 can occur (16*4*t2 = 152/5 > 28). I ran a centred exact Fincke-Pohst on the raw base sub basis. **506 vectors.**
- **D (`box_enum.py`):** exhaustive box on the LLL basis with |z_i| <= isqrt(floor(28 (G^-1)_ii)), bounds [6,3,2,2,2,2,2,2,2,1,1], 63,984,375 points. It uses exact int64 arithmetic on the scaled Gram; the worst |q| is 1.6e11, far below 2^62. **506 vectors.**
- A, B, C and D give the identical set: **506 vectors = 253 sign pairs**, matching the claimed 506.
- Layer counts: k=0: 330, k=+1: 88, k=-1: 88.
- No vector has v.v = 28 exactly. The largest norm below the cutoff is 966779567/34560000 (about 27.974).

## Check 5: certificates
- What: every enumerated v has a valid certificate (for v or -v), and every certificate is checked exactly.
- How: for each certificate I checked that v and every h are integer 11-vectors and every mu >= 0. I then formed w, beta and s = w.(v/2) - beta exactly and required s > 0 and (2s)^2 >= Lw (w.w). I also checked sublattice membership of each cert v by solving z = v sub^{-1} exactly and requiring z to be integral.
- Result:
  - 253 certificates, 253 required sign classes. **0 invalid, 0 missing, 0 not in the sublattice, 0 certs for vectors outside my enumeration, 0 duplicates.**
  - Each certificate uses between 1 and 6 vectors h.
  - **The minimum certified bound (2s)^2/(w.w) over all certs is exactly 7.** It is attained by 120 certs, which are exactly the 120 horizontal (k=0) vectors of norm 21. So the certs actually prove D(v)^2 >= 7 > Lw = 6.95 for every v.

## Check 6
**(a) Shortest vector.** The shortest nonzero vector of the sublattice G11 has norm 436970447/34560000 (about 12.6438). It is attained only by ±(0,...,0,4), the vertical generator, whose norm is 16 q.

**(b) Tightness (`tight.py`).** For each cert I built the KKT point x = v/2 + sum a_h h on the faces 2x.h = h.h of its mu-support. I then proved x is in V(L11) exactly: I checked 2 x.l <= l.l against every l in L11 with l.l <= 4 max|x|^2. Those are the only vectors that could cut x off. There are 5616 such l, found by my own LLL plus exact Fincke-Pohst. This gives the exact upper bound D(v)^2 <= 4|x - v/2|^2.
- All 253 points lie in V.
- For all 120 horizontal norm-21 vectors the upper bound is exactly **7**, equal to the cert lower bound. So **D(v)^2 = 7 exactly**, as SPEC11 states, and no certificate could prove more than 7 for them.
- For all 253 vectors, lower bound <= D^2 <= upper bound, with the gap at most 2.2e-4.
- So **min D(v)^2 over the short sublattice vectors is exactly 7. No vector has D^2 < 7.** The margin Lw - U = 1/20 is the slack the claim spends on the diameter side: U = 6.9 must be >= diam^2, while D^2 >= 7 is the actual separation.

**(c) Negative controls.** All of these fail as expected:

| Change | Result |
|---|---|
| Drop cert 0 | 1 missing |
| Halve the first mu of the tightest cert | 1 invalid ((2s)^2 < Lw w.w) |
| Negate one mu | invalid |
| Add 1 to one coordinate of one h | invalid |
| Lw := 7.01 | 122 invalid |
| cutoff := 29 | the enumeration needs 313 classes, 60 missing |
| cutoff := 27 | the constants test fails (27 < 27.70) |
| Move one cert's v off the sublattice (last coordinate +1) | flagged as not in the sublattice, and the original v is then missing |

Informational: Lw = 6.96 still passes, as expected, because the true minimum is 7.

## Scope / caveats (not checked here)
- I did not check U = 69/10 >= U11 = 4 R2_upper(L10) + t2, which needs the 10-dim covering-radius certificate. With t2 = 19/40 it requires R2_upper(L10) <= 1.60625. This is the load-bearing gap: if diam^2 exceeded 6.9 the cutoff argument would also need re-checking.
- I did not check the lamination lemma or the colouring lemma beyond reading them. Both read correctly to me: the lamination uses heights j t with offsets j c, and the colouring needs diam < min D.

## Commands run (from /home/user/idea-loop/review3/sep unless noted)
```
date; cd /home/user/idea-loop/prestige-geo/chrom; ls; ls d11; mkdir -p /home/user/idea-loop/review3/sep; wc -c d11/SPEC11.md FORMATS.md SPEC.md d11/*.json lattice_28812.json
cat d11/SPEC11.md FORMATS.md SPEC.md
python3 -c "<print keys/first cert of the three JSON files>"; python3 -c "import scipy" (absent); python3 -c "help(flint.fmpz_mat.lll)"; nproc; uptime
python3 -c "import numpy"; python3 -c "<flint gram-LLL toy test>"
python3 - <<EOF (two small in-place text edits of sep_check.py) EOF
OMP_NUM_THREADS=1 FLINT_NUM_THREADS=1 nice -n 5 taskset -c 0 python3 sep_check.py | tee sep_check.log   (first run: FAIL only because my "Lw+1/100" control was mis-designed: 6.96 < 7 legitimately passes; fixed to Lw=7.01, 6.96 kept as informational)
OMP_NUM_THREADS=1 taskset -c 0 python3 sep_check.py > sep_check.log
taskset -c 0 python3 box_size.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0 python3 box_enum.py | tee box_enum.log
OMP_NUM_THREADS=1 taskset -c 0 python3 tight.py min > tight_min.log; OMP_NUM_THREADS=1 taskset -c 0 python3 tight.py all > tight_all.log
python3 -c "<summaries of tight_*.log; string diff of the two gram fields>"
rm -rf __pycache__
```

## Deviations
- The box count runs on the LLL-reduced basis, not the raw one, because the raw box is far larger. It is still exhaustive, with exact bounds derived from the inverse Gram.
- Check 6(b) goes further than asked: I computed exact upper bounds on D(v)^2 for all 253 vectors, not just one horizontal vector.
- Everything ran pinned to one core (`taskset -c 0`), and the total runtime was a few seconds.
- No commits, no pushes, and no edits under `prestige-geo/`.
