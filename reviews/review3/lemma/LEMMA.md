# The 1-dim lamination lemma, written out in full (review3)

Notation. G10 (10x10) = Gram of `chrom/lattice_28812.json`, G11 (11x11) = Gram of `chrom/d11/lattice_115248.json`. Both are
positive definite (checked exactly: all LDL pivots > 0, `lemma_check.py`). Write G11 = [[G10, g], [g^T, q]] (checked exactly: the
leading 10x10 block of G11 equals G10 entry by entry), c := G10^{-1} g (exact rational 10-vector) and t2 := q - g^T c.

## Step 0: realisation of L11 as a laminated lattice
Let b_1..b_10 in R^10 be any basis with Gram G10 (exists since G10 is positive definite; e.g. from a Cholesky factor) and
L10 = Z b_1 + ... + Z b_10. Put t := sqrt(t2) (t2 = 19/40 > 0, exact), e_i := (b_i, 0) in R^11 (i <= 10) and
e_11 := (sum_i c_i b_i, t). Then
- e_i . e_j = (G10)_ij for i, j <= 10;
- e_i . e_11 = sum_k c_k (G10)_ik = (G10 c)_i = g_i;
- e_11 . e_11 = c^T G10 c + t2 = g^T G10^{-1} g + q - g^T G10^{-1} g = q.
So (e_1..e_11) has Gram G11 (also checked by exact substitution in `lemma_check.py`). A lattice is determined up to an isometry of
R^11 by the Gram matrix of a basis, and covering radius and Voronoi cell diameter are invariant under isometries, so we may take
L11 = Z e_1 + ... + Z e_11. Every point of L11 is sum_{i<=10} z_i e_i + j e_11 = (l + j u, j t) with l in L10, j in Z, u := sum c_i b_i.
So L11 is the disjoint union over j in Z of the layers (L10 + j u) x {j t}.

## Step 1: R(L11)^2 <= R(L10)^2 + t2/4
R(L) := max_{x} dist(x, L) (a maximum: dist(., L) is continuous and L-periodic, so it attains its sup on a compact fundamental domain).
Let x = (y, h) in R^10 x R. Choose j in Z with |h - j t| <= t/2 (j = nearest integer to h/t). The translate L10 + j u has the same
covering radius as L10, so there is l in L10 with |y - (l + j u)| <= R(L10). The point p = (l + j u, j t) lies in L11 and
|x - p|^2 = |y - l - j u|^2 + (h - j t)^2 <= R(L10)^2 + t^2/4. Hence dist(x, L11)^2 <= R(L10)^2 + t2/4 for every x. []

## Step 2: diam(V)^2 <= 4 R(L10)^2 + t2 =: U11
V := closed Voronoi cell of 0 in L11 = {x : |x| <= |x - p| for all p in L11}. For x in V, |x| = dist(x, L11) <= R(L11). For x, x' in V,
|x - x'| <= |x| + |x'| <= 2 R(L11). So diam(V)^2 <= 4 R(L11)^2 <= 4 R(L10)^2 + t2. []

## Step 3: R(L10)^2 <= max over the vertices of P
For any finite set H of nonzero vectors of L10, the Voronoi cell V10 of L10 satisfies V10 ⊆ P := {x : 2 x.h <= h.h for h in H}
(x in V10 => |x|^2 <= |x - h|^2 <=> 2 x.h <= h.h). R(L10) = max_{x in V10} |x| (every point of R^10 is a lattice translate of a point
of V10, and for x in V10 dist(x, L10) = |x|). If P is bounded, it is a polytope and the convex function |x|^2 attains its max over P
at a vertex. So R(L10)^2 <= max_{x in V10} |x|^2 <= max_{x in vert P} |x|^2. Here H = the 1626 integer vectors `facet_vectors` of
`chrom/covrad/outL10_28812/L10_28812.covrad.json` (integers, so in L10; the file's Gram equals G10 exactly). Neither relevance nor
completeness of H is needed for the upper bound; only boundedness of P and completeness of the vertex list (review3 step 1).

## Exact numbers (from `lemma_check.py`, log `lemma_check.log`)
- c = (-1/60, -3/32, -11/160, -39/160, 9/160, -1/240, 131/480, -5/96, 23/60, 187/480) = the file's `c_L10coords`.
- t2 = 19/40 (= last LDL pivot of G11 = det G11 / det G10; = the file's `t2`).
- With R2 := max over vert P = 24660631/15595200 (to be confirmed by review3 step 1): U11 = 4 R2 + t2 = 26512561/3898800 ~ 6.800185
  <= U = 69/10 (dcert), slack 0.0998. The dcert's U stays valid for any R2 <= 257/160 = 1.60625.

## Step 4: assembling the bound (colouring lemma, chrom/SPEC.md)
Let G11sub be the sublattice spanned by the rows of `sub`. The separation check (review3/sep/SEP.md) shows D(v)^2 >= Lw = 139/20
for every nonzero v in G11sub, where D(v) := 2 dist(v/2, V) = dist(V, V + v) (V convex and centrally symmetric; proof in the
adversarial remarks below). With diam(V)^2 <= U11 <= 69/10 < 139/20 <= D(v)^2:
pick r with diam(V) < r < sqrt(Lw). Tile R^11 by the half-open translates V' + p (p in L11, V' a fundamental domain with
int V ⊆ V' ⊆ V), colour V' + p by the coset p + G11sub. Two points of one colour are either in one tile (distance <= diam V < r) or
in tiles p != p' with p - p' in G11sub \ {0}, at distance >= dist(V + p, V + p') = D(p - p') >= sqrt(Lw) > r. So no two points of one
colour are at distance r; rescaling by 1/r gives a proper colouring of the unit-distance graph of R^11 with [L11 : G11sub] = |det sub|
= 115248 colours. []
Checked for this step: the dcert certificate inequality gives dist(v/2, V) >= s/|w| (V ⊆ {x : w.x <= beta} since every h is in L11
and mu_h >= 0), so D(v)^2 >= 4 s^2/(w.w) >= Lw; vectors with v.v >= cutoff = 28 have D(v) >= |v| - diam(V) >= sqrt(28) - sqrt(6.9)
>= sqrt(6.95) (exact: 28 - Lw - U = 283/20 > 0 and (283/20)^2 - 4 Lw U = 3361/400 > 0).

## Adversarial remarks
- The lemma is the standard "laminated lattice" covering bound; the only lattice-specific inputs are (a) leading block of G11 = G10,
  (b) t2 > 0, (c) an upper bound on R(L10)^2. (a) and (b) are exact checks above; (c) is step 1 of the review.
- D(v) = dist(V, V + v): for x in V, y in V + v, write y = x' + v; |y - x| = |v - (x - x')| and (x - x')/2 ranges over V (V convex,
  symmetric), so min |y - x| = 2 min_{z in V} |v/2 - z| = 2 dist(v/2, V). Correct.
- The bound uses diam(V) <= 2 R(L11), which may be loose; looseness only costs slack, not validity.
