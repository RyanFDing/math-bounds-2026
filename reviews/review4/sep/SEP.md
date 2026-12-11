# review4 / sep: independent check of the separation side of chi(R^14) <= 3720087 = 7*3^12

Subagent S, run review4, branch cloud-review4. All my own code (`review4/sep/*.py`), written from SPEC14.md, FORMATS.md, SPEC.md
and the raw JSON only. Every accept/reject decision is exact (Python `Fraction`/`int`). Floats appear only in item 6, where
they pick a candidate point that is then certified exactly, and in printed approximations.

Scope: the separation part only, meaning D(v)^2 >= Lw for all nonzero v in Gamma14, plus the colour count and the cutoff
inequality. I did not check the diameter bound U = 149/10 (Lemmas B, C and D, k12_holes): it was not in my task.

## Result

| item | verdict | exact numbers |
|---|---|---|
| 1 G sanity | **PASS** | G symmetric. Exact LDL pivots are all > 0: 4, 3, 3, 8/3, 2, 7/4, 12/7, 3/2, 9/8, 1, 1, 3/4, 73/20, 219/80. det G = 11654523/1600. dcert gram and sub are identical to lattice14's. claim/dcert/lattice fields match: colours 3720087 (3 files), tau2 73/20, U_used = dcert U = 149/10, Lw 77/5, cutoff 61. G12 (leading 12x12 block) is integral with det 729. K12 vectors: **756 of norm 4**, 4032 of norm 6, none of norm < 4, so the min norm is 4. |
| 2 colour count | **PASS** | sub rows are integer vectors and det sub = **3720087 = 7*3^12** (own Gaussian elimination). Structure: rows 1-12 = 3 e_i, rows 13-14 = (0..0, 3, 1) and (0..0, -1, 2), with 2x2 det 7. So Gamma14 = {(3k, a, b) : k in Z^12, a = 3b mod 7}. This is 3*K12 (norms 9x those of K12) plus a rank-2 layer part, an index-7 sublattice of the triangular layer (min Q(a,b) = a^2 - ab + b^2 = 7, projected norm 7*tau2 = 511/20). Schur complement = (73/20)[[1,-1/2],[-1/2,1]] exactly, and c13, c14 recomputed = the file values (lcm of denominators 120). |
| 3 cutoff | **PASS** | 61 - Lw - U = 307/10 >= 0 and (307/10)^2 = 94249/100 >= 4 Lw U = 22946/25 (= 91784/100). Lw > U holds. Remark: with U = 149/10, cutoff 61 allows at most Lw ~ 15.60. |
| 4 enumeration | **PASS** | Both methods find **5274** nonzero v in Gamma14 with v.v < 61 (2637 +- pairs), and the **sets are identical**. No vector has v.v = 61. Breakdown: horizontal (a = b = 0) 4788 = 756 of norm 36 + 4032 of norm 54. Layer: 6 classes (a,b) in {+-(3,1), +-(1,-2), +-(2,3)}, 81 vectors each = 486. Layer norms range over [161957/3600, 191837/3600] ~ [44.99, 53.29]. |
| 5 certificates | **PASS** | 2637 entries, all valid: mu >= 0, h integer, v integer, v in Gamma14 and nonzero, t > 0, (2t)^2 >= Lw w.w. Missing 0, extras 0, duplicates 0. Each entry uses 1-4 h: 2394 use one, 213 use two, 21 use three, 9 use four. **min over entries of (2t)^2/(w.w) = 154675384656601710335674048871232234533132689 / 9740178107091968675990359500728444779070400 ~ 15.880139249608**. It is attained uniquely at entry 409, v = (-3,0,6,-3,3,-3,0,3,-3,-3,-3,0,1,-2), a layer vector with v.v = 173297/3600. Entries 405 and 410 are within 1e-15 of it. By class: horizontal norm 36 min = 16 exactly (all 378), horizontal norm 54 min = 24, layer min = the value above. The margin over Lw = 77/5 = 15.4 is ~0.48. |
| 6 upper bounds (not load-bearing) | done, exact | (i) For all 378 norm-36 vectors 3u, x = u/2 is exactly certified in V, so D(3u)^2 <= 4 u.u = 16. With the certified lower bound 16 this gives **D(3u)^2 = 16 exactly**. (ii) For all 243 layer entries plus the norm-54 argmin, a rational x in V is certified exactly, giving exact upper bounds. Each one lies within **2.7e-12** of the certificate's lower bound (norm-54 argmin: UB = 24 = LB). For entry 409, UB - LB = 1.24e-12. **The true min of D(v)^2 over nonzero v in Gamma14 is therefore 15.880139249608 (+- 2e-12)**. The certificates are essentially optimal, and Lw = 77/5 is ~0.48 below the true minimum (and ~0.5 above U). |
| 7 negative controls | **PASS** | The checker rejects each of the following. (a) Perturbed mu: mu_1 *= 0 on entry 378 (inequality fails), mu_1 *= 50 on entry 429 (inequality fails, along with 50 of the other 243 multi-h entries treated separately), mu -> -1 on entry 0, h -> -h on entry 0 (t = -8 <= 0). (b) Deleting entry 0, 409 or 2636 (2 vectors without an entry each time). (c) Lw := min + 1e-15 (entries 405, 409, 410 fail). (c') Lw := exact min, and Lw := 79/5: both fail on the cutoff condition, since 61 < (sqrt Lw + sqrt U)^2. (d) An extra v not in Gamma14. (e) A duplicate entry. (f) U := Lw. The unmodified file is accepted. |

**Overall (separation side):** PASS. For every nonzero v in Gamma14, D(v)^2 >= 77/5 = Lw > U = 149/10. Two cases cover it:
- v.v < 61: exact certificates, complete by two independent enumerations.
- v.v >= 61: D >= |v| - diam >= sqrt 61 - sqrt U >= sqrt Lw.

This conditional on diam(V)^2 <= U, which is outside this review. The colour count is 3720087 = 7*3^12. I found no issues.

## Method

- **check_sanity.py** (items 1-3):
  - Exact LDL of G in Fractions.
  - Exact Gaussian-elimination determinants of G12 and of sub.
  - Exact enumeration of K12 vectors of norm <= 6, using enum_a's `fp_enum`.
  - Schur complement and c13, c14 recomputed with my own Fraction inverse of G12.
  - Cutoff inequality in rationals.
- **enum_a.py** (method a):
  - Gram of Gamma14 = sub G sub^T.
  - My own exact Gram-based LLL (Fractions, delta = 99/100). It returns T with det T = 1, and the reduced diagonal is 36 x12, 175097/3600, 161957/3600.
  - Exact Fincke-Pohst on the reduced Gram (LDL in Fractions, last coordinate first). The integer range at each level is found exactly by walking outward from floor(c) while (x-c)^2 <= r; this is complete because the condition is convex in x.
  - Every point is mapped back to L14 coordinates, and its norm is recomputed with the original G (must equal the reduced-Gram norm).
  - Strict < 61 filter.
  - 34980 tree nodes.
- **enum_b.py** (method b): shares only the JSON loader. No LLL and no shared enumerator.
  - Gamma14 membership description checked by exact solves.
  - v = (3k, a, b) with a = 3b mod 7, and v.v = 9 |k + o|^2_{G12} + tau2 Q(a,b), where o = (a c13 + b c14)/3. c13, c14 and tau2 come from my own solver, and the identity is asserted for every vector.
  - Layer pairs are taken from the box |a|, |b| <= 6, which is complete since (3/4)*49*tau2 > 61.
  - For each pair, exact close-vector enumeration in K12. It uses the opposite decomposition G12 = M^T E M (M unit lower, coordinates fixed first to last) and integer-isqrt intervals with exact fix-ups.
  - Final exact norm with the full 14x14 G, then the two sets are compared.
- **check_dcert.py** (item 5):
  - Implements the FORMATS part-2 check per entry, all exact.
  - Membership of v in Gamma14 by an exact solve of x sub = v, requiring x integral.
  - Coverage against the enumerated set, up to sign; duplicates and extras flagged.
  - Records (2t)^2/(w.w) per entry.
- **upper_bound.py** (item 6):
  - A float Hildreth projection of v/2 onto a growing set of half-spaces picks x. The working set grows from exact near-point enumerations.
  - x is rounded to rationals and certified in V exactly: every lattice point p with |x-p|^2 <= |x|^2 is enumerated exactly (enum_b's cvp_all on the full G), and none may satisfy |x-p|^2 < |x|^2. Where some did, x was scaled by an exact lam <= 1, and the result was re-verified.
  - D(v)^2 <= 4|v/2 - x|^2, exactly.
- **negcontrols.py** (item 7): mutations of the dcert dict passed to `check_dcert.check`.

Logs: /tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/sep/*.log; vector lists: enum_a.json, enum_b.json; ratios: dcert_ratios.json; upper bounds: upper_all.json (same folder, not in git).

## Commands run (cwd /home/user/idea-loop/review4/sep unless stated)

- `git branch --show-current`; `ls`; `cat` of the allowed files: SPEC14.md, claim14.json, lattice14.json, FORMATS.md, SPEC.md.
- Python one-liners: inspecting dcert14.json keys and sizes; checking for python-flint, gmpy2, scipy and sympy (none installed); post-hoc extraction of exact minima from the scratch JSON.
- `python3 check_sanity.py` (0.7 s)
- `python3 enum_a.py` (1.8 s)
- `python3 enum_b.py` (2.9 s)
- `python3 check_dcert.py` (1.6 s)
- `python3 upper_bound.py few` (3 s)
- `python3 upper_bound.py all` (46 s)
- `python3 negcontrols.py`, run twice (~9 min each, single core). The first run printed a final "False" only because of my own over-strict expectation in control (c): I expected only entry 409 to fail at Lw = min + 1e-15, but entries 405 and 410 are within 1e-15 too. I fixed the expectation and reran; all controls behaved as expected.

## Deviations / skips

- **python-flint and gmpy2 are not installed** in any Python on this machine, contrary to the brief. Everything is pure Python Fraction/int, and method (b) is my structured enumerator rather than flint's fmpz_lll.
- Not read: r12/records/chi14/README.md (not on the allow-list), k12_holes.json and the simplex files (diameter side, out of scope). No producer or verifier code was opened.
- The K12 norm-4 count (item 1) uses the same `fp_enum` routine as method (a). Method (b) gives an independent confirmation: it finds 756 norm-36 vectors in 3*K12.
- Item 6 reuses method (b)'s `udu`/`cvp_all` for the exact V-membership test. This is acceptable because item 6 is not load-bearing.
- Control (c): raising Lw above the certified minimum also breaks the global cutoff condition (61 needs Lw <~ 15.60). The checker therefore reports both errors; the per-entry failures (entries 405, 409, 410) are listed separately.
- The diameter bound U (Lemmas B-D) was not checked: not part of this task.
- Nothing was committed or pushed. At most 1 core was used.
