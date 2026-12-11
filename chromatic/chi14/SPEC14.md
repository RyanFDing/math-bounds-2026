# SPEC14 (run r12): chi(R^14) <= [L14 : Gamma14] = 7 * 3^12 = 3720087 (exact statements)

Everything is rational / integer; lattice data in lattice coordinates (prestige-geo/chrom/FORMATS.md conventions).

## Data (claim file `claim14.json`)
- `gram12`: integer 12 x 12 Gram G12 of a basis of K12 (Coxeter-Todd lattice, min norm 4, det 3^6 = 729).
- `k12_holes`: Delaunay-cell certificate of K12 (format below): a list of cell types, each with a squared radius r2 and a list of centres
  z (rational 12-vectors in K12 coordinates, given modulo K12). From it: Rd2 := max r2 (claimed 8/3), Z_d := centres of the types with
  r2 = Rd2, Rs2 := max r2 over the other types (claimed 56/27).
- `gram`: rational 14 x 14 Gram G of a basis b_1..b_14 of L14 with G[0..11][0..11] = G12 (b_1..b_12 = the K12 basis, embedded as (k, 0)).
- Layer: Lambda = projection of L14 onto span(b_1..b_12)^perp; Gram of the projections of b_13, b_14 = exact Schur complement
  S = G[12..13][12..13] - G[12..13][0..11] G12^{-1} G[0..11][12..13]. Required: S = tau2 * [[1, -1/2], [-1/2, 1]] with tau2 > 0 rational
  (triangular lattice of side tau = sqrt(tau2)).
- Horizontal offsets: c_l := G12^{-1} G[0..11][l] (rational 12-vector, K12 coordinates) for l = b_13, b_14, and for the third edge
  l3 = b_13 + b_14 (whose projection has norm tau2 as well, since S has off-diagonal -tau2/2): c_l3 = c_13 + c_14.
- `sub`: 14 integer rows (L14 coordinates) = basis of Gamma14; colours = |det sub| (= 3720087).
- `dcert`: FORMATS part-2 separation certificate (n = 14) for (G, sub) with U, Lw, cutoff.

## Lemma A (colouring lemma; prestige-geo/chrom/SPEC.md, dimension-free)
V = closed Voronoi cell of L14, D(v) = 2 dist(v/2, V). If diam(V) < min_{0 != v in Gamma14} D(v), then chi(R^14) <= [L14 : Gamma14].

## Lemma B (Delaunay bound for K12; self-contained via the certificate)
Certificate checks (all exact): for every listed centre z with radius r2: (i) no lattice point p has |p - z|^2 < r2; (ii) the set P_z of
lattice points with |p - z|^2 = r2 affinely spans R^12; (iii) the listed centres are pairwise distinct modulo K12; (iv) the sum over all
listed centres of vol(conv P_z) equals covol(K12) (equivalently, in lattice coordinates, the normalised volumes 12! vol sum to 12!).
Claim 1: the cells conv(P_z) + k (z listed, k in K12) have pairwise disjoint interiors. Proof: two different cells come from spheres
S1 = S(z1, r1), S2 = S(z2, r2) with different centres (by (iii), translates of distinct listed centres differ, and translates of one
centre by different k differ). pow_i(y) := |y - z_i|^2 - r_i^2 is affine in pow_2 - pow_1 = 2 y.(z1 - z2) + const, non-constant since
z1 != z2. Vertices of cell 1 lie on S1 and (by (i) for sphere 2) not inside S2: pow_1 = 0 <= pow_2, so cell 1 lies in {pow_2 - pow_1 >= 0};
likewise cell 2 lies in {pow_2 - pow_1 <= 0}; the interiors are on opposite sides of a hyperplane. []
Claim 2: these cells cover R^12. Proof: their union is closed (locally finite family); the cells are interior-disjoint and K12-periodic with
total volume covol(K12) per period (iv), so the complement is an open set of measure zero, hence empty. []
Claim 3: for y in conv(P_z), dist(y, K12)^2 <= r2 - |y - z|^2. Proof: y = sum l_i p_i (convex), sum l_i |y - p_i|^2 = r2 - |y - z|^2.
Hence for all y: f(y) := dist(y, K12)^2 <= g(dist(y, DH)), g(r) := max(Rd2 - r^2, Rs2), DH := Z_d + K12 (deep centres), and in particular
R(K12)^2 <= Rd2.

## Lemma C (two-layer bound)
Let M = K12 x {0} + Z (c, tau) in R^13 (c in R^12, tau > 0) and delta <= dist(c, DH - DH). Then R(M)^2 <= Bnd(delta, tau2) where
phi(A, B) := max_{h in [0, tau]} min(A + h^2, B + (tau - h)^2) =
   A if B - A + tau2 < 0;  B if B - A - tau2 > 0;  else A + (B - A + tau2)^2 / (4 tau2),
Bnd(delta, tau2) := sup { phi(g(r1), g(r2)) : r1, r2 >= 0, r1 + r2 >= delta }.
Proof. x = (y, h'); pick j with h' in [j tau, (j+1) tau], y' = y - j c, h = h' - j tau. The points (k + j c, j tau) and (k + (j+1) c, (j+1) tau)
(k in K12) lie in M, so dist(x, M)^2 <= min(f(y') + h^2, f(y' - c) + (tau - h)^2). With r1 = dist(y', DH), r2 = dist(y' - c, DH):
if y' is within r1 of d1 in DH and y' - c within r2 of d2 in DH then |c - (d1 - d2)| <= r1 + r2, so r1 + r2 >= delta. Lemma B and monotonicity
of min(., .) give dist(x, M)^2 <= phi(g(r1), g(r2)) <= Bnd. []
Since DH is contained in the dual lattice K12* (checked exactly: every deep centre z has G12 z integral), DH - DH is in K12*, so
delta := dist(c, K12*) is admissible. Exact evaluation: g is decreasing, phi is non-decreasing in both arguments, so the sup is attained on
r1 + r2 = delta (r1 in [0, delta]); for a partition 0 = a_0 < a_1 < ... < a_K = delta of r1, Bnd <= max_k phi(g(a_k), g(delta - a_{k+1})).
Any rational delta0 with delta0^2 <= dist(c, K12*)^2 may be used (Bnd is non-increasing in delta).

## Lemma D (strip lemma; prestige-geo/chrom/SPEC.md, proved there)
With K = K12 and the triangular layer of side tau: R(L14)^2 <= max_l R(M_l)^2 + tau2/12, M_l = K + Z l for the three edge directions
l in {b_13, b_14, b_13 + b_14}; M_l is a lattice of the form of Lemma C with c = c_l and tau2 the same.
Hence diam(V)^2 = 4 R(L14)^2 <= U0 := 4 (max_l Bnd(delta_l, tau2) + tau2/12), delta_l^2 <= dist(c_l, K12*)^2.

## Separation (FORMATS part 2, n = 14)
dcert with U >= U0, Lw > U, cutoff >= (sqrt Lw + sqrt U)^2; for every nonzero v in Gamma14 with v.v < cutoff a certificate for v or -v
(h lattice vectors of L14, mu_h >= 0, t = w.(v/2) - beta > 0, (2t)^2 >= Lw w.w). Then D(v)^2 >= Lw for all nonzero v in Gamma14.

## Conclusion
diam(V)^2 <= U0 <= U < Lw <= min D(v)^2, so chi(R^14) <= |det sub| = 3720087.

## Format of the K12 Delaunay certificate (`k12_holes.json`)
{ "gram": 12 x 12 integer strings (== gram12), "types": [ {"name": ..., "r2": "p/q", "den": d, "centres": [[12 ints], ...]} or
  {"name": ..., "r2": "p/q", "den": d, "centres_file": "FILE.txt.xz"}, ... ] }
A centre row [a_1..a_12] with denominator den means z = (a_1/den, ..., a_12/den) in K12 coordinates (given modulo K12). A centres_file
has one centre per line (12 integers, xz-compressed text). Types found (r12 producer): deep r2 = 8/3 (den 3, 81 vertices), shallow
r2 = 2 (den 3, 18 vertices), simplices r2 = 56/27 (den 9, 13 vertices, 326592 centres, volume 3) and r2 = 52/25 (den 15, 13 vertices, 108864 centres, volume 5); 252*1894104 + 224*729 + 326592*3 + 108864*5 = 12!. The verifier must not
rely on these counts: it checks every listed centre and the volume identity itself. Rs2 = 52/25 (largest non-deep r2).
