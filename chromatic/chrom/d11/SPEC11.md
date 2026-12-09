# SPEC: chi(R^11) <= 115248 (exact statements; run geo2, 2026-12-08)

Construction: Ivanov-Glushkova's numeric candidate (github ivaleo/Chromatic, audit-data/pseudolattice_20260807/REPORT_msv.md,
"laminating the 28812 base", m = 4), rationalised and re-optimised here. Everything below is exact (rationals only).

## Data
- Base: `chrom/lattice_28812.json`: rational Gram G10 (10 x 10) of a basis b_1..b_10 of L10, and `sub` (10 integer rows, L10
  coordinates) = a basis of G10, |det sub| = 28812.
- L11 (file `chrom/d11/lattice_115248.json`): rational Gram G11 (11 x 11) of a basis b_1..b_11 with G11[0..9][0..9] = G10
  (the first ten basis vectors are b_i of L10, embedded as (b_i, 0)). Write g = G11[0..9][10] (column), q = G11[10][10],
  c = G10^{-1} g (rational 10-vector) and t2 = q - g^T G10^{-1} g (exact Schur complement). Geometrically b_11 = (sum c_i b_i, t) with
  t = sqrt(t2) > 0, i.e. L11 = L10 x {0} + Z (c, t): a stack of translates of L10 at heights j t, the j-th translated by j c.
- G11 (`sub` of lattice_115248.json): 11 integer rows in L11 coordinates: the 10 rows of the base `sub` padded with a 0, and
  (0, ..., 0, m) with m = 4. Index |det| = 4 * 28812 = 115248. (Any integer sub with the right determinant is acceptable to the
  colouring lemma; the verifier just takes |det sub| as the colour count.)

## Colouring lemma (as in chrom/SPEC.md, dimension-free)
V = closed Voronoi cell of L11, D(v) = 2 dist(v/2, V). If diam(V) < min over nonzero v in G11 of D(v), then
chi(R^11) <= [L11 : G11].

## Diameter: 1-dim lamination lemma
Lemma. R(L11)^2 <= R(L10)^2 + t2/4, hence diam(V)^2 = 4 R(L11)^2 <= U11 := 4 R(L10)^2 + t2.
Proof. Let x = (y, h) in R^10 x R. Pick an integer j with |h - j t| <= t/2. The points of L11 at height j t are
{(l + j c, j t) : l in L10}, a translate of L10 inside the hyperplane at height j t, so some l has |y - j c - l| <= R(L10).
Hence dist(x, L11)^2 <= R(L10)^2 + (h - j t)^2 <= R(L10)^2 + t2/4. []
R(L10)^2 <= R2_upper(L10) from the exact covering-radius certificate of L10 (FORMATS.md part 1, n = 10:
`chrom/covrad/outL10_28812/L10_28812.covrad.json`, vertex file `bfs/vertices.txt`; membership, tight rank 10, exact max, and
completeness by adjacency closure, as for the proved 21609 cell). So U11 := 4 R2_upper(L10) + t2 >= diam(V)^2.

## Separation
Separation certificate (FORMATS.md part 2, n = 11) `chrom/d11/dcert_115248.json` for (G11 Gram, G11 sub) with field U >= U11,
Lw > U, cutoff >= (sqrt Lw + sqrt U)^2. Each certificate uses lattice vectors h of L11 (V lies in {x : 2 x.h <= h.h}),
mu_h >= 0, w = sum mu_h h, beta = sum mu_h (h.h)/2, s = w.(v/2) - beta; requires s > 0 and (2 s)^2 >= Lw (w.w), giving
D(v)^2 >= Lw. The verifier enumerates ALL nonzero v in G11 with v.v < cutoff itself and requires a certificate for v or -v.
Vectors with v.v >= cutoff need none: D(v) >= |v| - diam(V) >= sqrt(cutoff) - sqrt(U) >= sqrt(Lw).
(Horizontal vectors of G10 have D^2 = 7 exactly, so necessarily Lw <= 7 and U11 < 7.)

## Conclusion
diam(V)^2 <= U11 <= U < Lw <= min D(v)^2, so chi(R^11) <= 115248.
Previous: 137781 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, 2026-11-25, unrefereed); 3^11 = 177147 before.

## Claim file `chrom/d11/claim_115248.json`
{ "colours": 115248, "n": 11, "lattice": "chrom/d11/lattice_115248.json", "base_lattice": "chrom/lattice_28812.json",
  "base_covrad": "chrom/covrad/outL10_28812/L10_28812.covrad.json", "dcert": "chrom/d11/dcert_115248.json" }
Verifier checks: base_covrad gram == base gram; covrad certificate valid and complete (n = 10); G11 leading block == G10;
t2 > 0 (exact Schur complement); U11 = 4 R2_upper + t2 <= dcert U; Lw > U; cutoff >= (sqrt Lw + sqrt U)^2 (exact:
cutoff >= Lw + U and (cutoff - Lw - U)^2 >= 4 Lw U); dcert gram/sub equal the lattice file's; |det sub| = colours;
every certificate valid; every nonzero v in G11 with v.v < cutoff has a certificate (up to sign).
