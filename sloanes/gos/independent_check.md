# Independent check of Game of Sloanes records

Checked 2026-12-07 with scripts in `gos/indep/` (`exactcheck.py`, `gauss48.py`), written from scratch; no existing checker code was read or reused. Single core, OMP_NUM_THREADS=1.

**Result: no failures.** Every one of our 18 files beats its SOTA file by much more than 1e-8 (exact test). Every file has rank d and no parallel pair. The 6x48 construction is verified exactly.

## Method

- Each decimal string is read as an exact rational (`fractions.Fraction`), then all entries are scaled by the lcm of the denominators to Gaussian integers. Scaling does not change coherence.
- For every pair, |<u_i,u_j>|^2 / (|u_i|^2 |u_j|^2) is an exact rational, and the maximum is found by exact integer cross-multiplication. So coherence^2 is known exactly.
- Coherence = sqrt(that rational) is bracketed by integer square roots at 10^-30 resolution. The listed value is the floor, and the true value lies in [shown, shown + 1e-30].
- Certification is the exact test of sqrt(r_ours) + 1e-8 < sqrt(r_sota). It is rewritten without square roots: R = r_sota + 1e-16 - r_ours > 0 and 4e-16 r_sota < R^2, all in exact rationals.
- Rank: det(sum_i u_i u_i^*) != 0, checked by exact Fraction elimination of the realified 2d x 2d matrix [[B,-C],[C,B]]. Its determinant is |det(B+iC)|^2.
- No parallel pair: the exact max of |cos|^2 is < 1, and no vector is zero.

## Table (coherence truncated to 20 digits; rigorous error < 1e-30)

| cell | our file | our coherence | SOTA coherence (from sotafiles) | margin (SOTA - ours) | rank d / no parallel | certified (ours + 1e-8 < SOTA) |
|---|---|---|---|---|---|---|
| 3x24 | 3x24_0.719055483601.txt | 0.71905548360127726861 | 0.71906477073738069632 | 9.287e-06 | 3 / yes | yes |
| 3x34 | 3x34_0.756494788500.txt | 0.75649478850069751196 | 0.75683479725362820609 | 3.400e-04 | 3 / yes | yes |
| 3x48 | 3x48_0.797791132109.txt | 0.79779113210948674647 | 0.79895120234617401120 | 1.160e-03 | 3 / yes | yes |
| 6x19 | 6x19_0.349160296499.txt | 0.34916029649993355922 | 0.34924736814806390377 | 8.707e-05 | 6 / yes | yes |
| 6x24 | 6x24_0.369589995598.txt | 0.36958999559825654587 | 0.36960536763909315599 | 1.537e-05 | 6 / yes | yes |
| 6x39 | 6x39_0.419726037253.txt | 0.41972603725396045299 | 0.42155506593817081314 | 1.829e-03 | 6 / yes | yes |
| 6x41 | 6x41_0.428957372232.txt | 0.42895737223258187967 | 0.42928569051060265205 | 3.283e-04 | 6 / yes | yes |
| 6x44 | 6x44_0.440958551844.txt | 0.44095855184442031098 | 0.44589711067290106763 | 4.939e-03 | 6 / yes | yes |
| 6x45 | 6x45_0.440958551844.txt | 0.44095855184442532511 | 0.45034980850219494671 | 9.391e-03 | 6 / yes | yes |
| 6x46 | 6x46_0.440958551844.txt | 0.44095855184434571635 | 0.45540758561854972809 | 1.445e-02 | 6 / yes | yes |
| 6x47 | 6x47_0.440958551844.txt | 0.44095855184434382265 | 0.45853134706547346424 | 1.757e-02 | 6 / yes | yes |
| 6x48 | 6x48_0.440958551845.txt | 0.44095855184457806381 | 0.46204952640237900830 | 2.109e-02 | 6 / yes | yes |
| 6x48 | 6x48_gauss_exact.txt | 0.44095855184409843175 | 0.46204952640237900830 | 2.109e-02 | 6 / yes | yes |
| 6x49 | 6x49_0.462836072782.txt | 0.46283607278213122252 | 0.46566441355826044995 | 2.828e-03 | 6 / yes | yes |
| 6x49 | 6x49_0.462900140287.txt | 0.46290014028772905314 | 0.46566441355826044995 | 2.764e-03 | 6 / yes | yes |
| 7x19 | 7x19_0.308638976003.txt | 0.30863897600378298495 | 0.30875133013913126191 | 1.124e-04 | 7 / yes | yes |
| 7x21 | 7x21_0.317134884513.txt | 0.31713488451320393373 | 0.31720048624199887706 | 6.560e-05 | 7 / yes | yes |
| 7x29 | 7x29_0.340405437156.txt | 0.34040543715628147712 | 0.34054289311848036660 | 1.375e-04 | 7 / yes | yes |

The smallest margin is in 3x24: 9.29e-6, which is still about 900 times the 1e-8 threshold.

SOTA file hashes (sha256, first 16 hex characters) used in this run: 3x24=1c52b4afe1001f0b, 3x34=159cb51fdd209252, 3x48=c979922428770150, 6x19=0d9140fd379fa245, 6x24=8456e23556911891, 6x39=8eb9068c3877c828, 6x41=3d9d2bf5a049e6c4, 6x44=0103a5ef3ffac23f, 6x45=3d9ff25f1d8611da, 6x46=cdb718a6fb9d91cc, 6x47=c1fd4d2aa9e3c826, 6x48=25e8e2e61880c129, 6x49=ce975ebbc219a439, 7x19=5f1ec70d8f6c3d9d, 7x21=be4024413fee951b, 7x29=c35fcc0393681960. Files in `sotafiles/` changed while this run was going on. For example, `6x48_sota.txt` appeared at 12:20 UTC, so the table holds only for these hashes.

Side note: `gos/sota.json` lists higher (weaker) 'best' values than the SOTA files for 6x41 (0.429327), 6x47 (0.459008) and 6x49 (0.465679). For the other listed cells the two agree to about 1e-15. The comparison above uses the SOTA files, which are the stricter reference.

## 6x48 construction (exact)

`gauss48.py` works in Z[zeta_42] = Z[z]/Phi_42(z), which is exact integer polynomial arithmetic. w = z^6 and zeta_6 = z^7, and chi_j(3^k) = zeta_6^{jk}. Each Fourier vector is scaled by sqrt 6 so that its entries are roots of unity. For each Fourier-Fourier pair, |<U,V>|^2 reduces to a rational integer, which is asserted. Fourier-basis pairs give |root|^2/6 = 1/6, and basis-basis pairs give 0. Each Fourier vector has norm^2 exactly 6, so it is a unit vector after scaling back.

| squared overlap | count |
|---|---|
| 0 | 120 |
| 1/36 | 126 |
| 1/6 | 252 |
| 7/36 | 630 |

These are all 1128 pairs. The maximum is 7/36, so coherence = sqrt(7)/6 = 0.440958551844098431750269292273... exactly, as claimed.

Proof sketch, which agrees with the computation. Write chi = conj(chi_j) chi_j' and a = c' - c.
- a = 0 and j != j': the sum over x of chi(x) is 0. This gives 7 x 15 = 105 pairs.
- a != 0 and j = j': the sum over x in F7* of w^{ax} is -1, so the squared overlap is 1/36. This gives 21 x 6 = 126 pairs.
- a != 0 and chi nontrivial: this is a Gauss sum with |G|^2 = 7, so the squared overlap is 7/36. This gives 21 x 30 = 630 pairs.
- Fourier vs basis: 1/6, 42 x 6 = 252 pairs. Basis vs basis: 0, 15 pairs.

**File check.** Each vector in `6x48_gauss_exact.txt` was normalised at 60 digits with mpmath, then matched one-to-one with the 48 formula vectors. The maximum entrywise difference is 6.0e-41 (< 1e-30), and the matching is a bijection. No phase adjustment was needed. The exact rational coherence of that file is 0.44095855184409843175..., which agrees with sqrt(7)/6 to about 1e-20.

## Commands
```
cd gos/indep
OMP_NUM_THREADS=1 python3 exactcheck.py ../../records/gos ../sotafiles results.json
OMP_NUM_THREADS=1 python3 gauss48.py ../../records/gos/6x48_gauss_exact.txt
```
The full results, including the exact coherence^2 rationals and the attaining pairs, are in `gos/indep/results.json`.
