# Independent verification report (verify2/verify_all.py)

Overall (A-D): **ALL PASS**; total runtime 31.5s. Check E (PPL completeness) is reported separately.

| check | result | detail | t(s) |
|---|---|---|---|
| A1 G symmetric positive definite (exact LDL^T) | PASS | symmetric=True, min pivot=0.375000, all pivots>0=True | 0.0 |
| A2 |det sub| = 28812 | PASS | det=28812 | 0.0 |
| A3 leading 9x9 block of G == covrad gram | PASS | exact equality of 81 entries | 0.0 |
| A4 Schur complement = s2*[[1,e/2],[e/2,1]] | PASS | s2=361/400 (0.902500), e=-1 | 0.0 |
| A5 W integer, W^T G W = G, det=+-1 | PASS | integer=True, isometry=True, det=1 | 0.0 |
| A6 W fixes span(b1..b8) setwise; W b9=b10; W b10 matches e | PASS | K-block zero below=True, det K-block=1, Wb9==b10:True, Wb10==[-1, -1]:True | 0.0 |
| B0 facet count, all integer, no symmetry key | PASS | 692 facets; max/h entry/=4; symmetry key absent | 0.0 |
| B1 int64 no-overflow bounds | PASS | max D=62380800, max/c/=114866305, slack bound 1.576e+13, norm bound 7.443e+12 (< 4.6e18) | 2.3 |
| B2 every listed vertex satisfies all 692 inequalities | PASS | 1031456 vertices; violating vertices=0 | 13.2 |
| B3 vertices pairwise distinct | PASS | 1031456 distinct of 1031456 | 14.7 |
| B4 tight constraints have rank 9 at every vertex | PASS | 1031456/1031456 certified (exact fallback on 262); tight count min/max=9/17; non-simple=261180 | 31.1 |
| B5 max_v c^T G9 c == R2_upper exactly | PASS | max=32730481/20793600 (=1.574065145); R2_upper=32730481/20793600; candidates checked exactly=152; vertices at max=152 | 31.2 |
| B6 vertex count | PASS | 1031456 vertices, 692 facets (completeness not checked here: relies on PPL comparison)  [B time 31.2s] | 31.2 |
| C0 dcert gram/sub/index equal lattice file | PASS |  | 31.2 |
| C1 U_calc = 4(R2+s2/12); dcert U >= U_calc | PASS | U_calc=34294333/5198400 (6.597094); dcert U=34294333/5198400 | 31.2 |
| C2 Lw > U | PASS | Lw=33/5=6.6, U=6.597094 | 31.2 |
| C3 cutoff >= (sqrt Lw + sqrt U)^2  (exact: m>=0 and m^2>=4 Lw U) | PASS | cutoff=27, (sqrtLw+sqrtU)^2=26.394188 | 31.2 |
| D0 enumeration (exact Fincke-Pohst with exact rational pruning) | PASS | 330 nonzero vectors with /v/^2<27 (165 up to sign); min /v/^2=3191/200=15.9550; time 0.1s | 31.4 |
| D1 every v (up to sign) has an entry | PASS | missing=0, extra entries (not in enumeration)=0, duplicates=0 | 31.4 |
| D2 all certificates valid (mu>=0, h integer, t>0, (2t)^2 >= Lw w^T G w) | PASS | 165/165 valid; failures=[]; min (2t)^2/(w^T G w) = 185286826181607723/26469546597372532 = 7.000000 (Lw=6.6) at v=(1, -2, 0, 0, 2, 3, 2, 3, 0, 0) | 31.5 |
| E PPL comparison | FAIL | verify/ppl_L9.json does not exist (completeness of vertex list UNCONFIRMED) | 31.5 |

Notes: B3/B4/B5 use int64 with explicit magnitude bounds (B1); the 9x9 rank certificates use float det of small integer h-rows with |det|>0.5 (Hadamard-bounded error << 0.5), exact Fraction fallback otherwise; max norm checked exactly on all vertices within 1e-9 relative of the float max. D enumeration is exact (rational Cholesky, integer ranges re-tested exactly), so nothing is missed.
