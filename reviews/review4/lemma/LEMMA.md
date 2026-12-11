# review4 / subagent L: proofs of Lemmas A-D for chi(R^14) <= 3720087, and issues in SPEC14.md

Scope: everything downstream of the K12 Delaunay tiling. INPUTS taken from the lead's separate check of the tiling
(Lemma B hypotheses (i)-(iv)): the tiling exists as described, Rd2 = 8/3 (deep type), Rs2 = largest r2 of the other
types, and Claim 3. I read the type headers myself: deep 8/3, shallow 2, simplex_den9 56/27, simplex_den15 52/25, so
**Rs2 = 52/25** (52/25 = 2.08 > 56/27 = 2.0741 > 2). The exact numbers quoted here are computed in CHECK.md.

Notation. L = L14 with basis b_1..b_14 and Gram G (lattice14.json). K = Z b_1 + ... + Z b_12 (a copy of K12, Gram G12),
K_R = span_R(K). pi = orthogonal projection onto K_R^perp (dimension 2). For a lattice M, R(M) = covering radius in
span_R(M) = max over x in span_R(M) of dist(x, M). V = closed Voronoi cell of L at 0. For y in K_R, f(y) = dist(y, K)^2.
All norms in K_R are |y|^2 = y^T G12 y in K coordinates.

---------------------------------------------------------------------------------------------------------------------
## Lemma A (colouring lemma)

**Statement.** Let L be a lattice in R^n, Gamma a sublattice of finite index, V the closed Voronoi cell of L,
D(v) := dist(V, V + v). Suppose there are reals 0 <= U < Lw with diam(V)^2 <= U and D(v)^2 >= Lw for every
nonzero v in Gamma. Then chi(R^n) <= [L : Gamma].

**Facts used.**
(A1) V is compact, convex and centrally symmetric (V = {x : 2 x.h <= h.h for all h in L}, and -V = V because L = -L).
(A2) diam(V) = 2 R(L): for x in V, -x in V, so diam >= 2|x| for all x in V, diam >= 2 max_V |x| = 2R; conversely
|a - b| <= |a| + |b| <= 2R. (max_V |x| = R(L): every x is congruent mod L to a point of V, and for x in V the nearest
lattice point is 0.)
(A3) D(v) = 2 dist(v/2, V): dist(V, V + v) = min_{a,b in V} |v + b - a| = dist(v, V - V) and V - V = V + (-V) = V + V
= 2V for convex symmetric V; dist(v, 2V) = 2 dist(v/2, V). (This identity is what the dual certificates bound.)
(A4) Cutoff: D(v) >= |v| - diam(V), since for a, b in V, |v + b - a| >= |v| - |b - a| >= |v| - diam(V).
Hence if |v|^2 >= cutoff >= (sqrt(Lw) + sqrt(U))^2 and diam(V) <= sqrt(U), then D(v) >= sqrt(Lw) + sqrt(U) - sqrt(U)
= sqrt(Lw), i.e. D(v)^2 >= Lw. So certificates are needed only for the finitely many v in Gamma with |v|^2 < cutoff.

**Proof of Lemma A.** (1) A tiling by half-open cells: for x in R^n let N(x) be the (finite, nonempty) set of lattice
points nearest to x, and p(x) := the lexicographically smallest element of N(x). Since N(x + q) = N(x) + q for q in L
and the lexicographic order is translation invariant, p(x + q) = p(x) + q. Let V' := {x : p(x) = 0}. Then V' is
contained in V (0 is a nearest point), and R^n is the disjoint union of the sets V' + q, q in L (x lies in V' + p(x)
and in no other). (No measurability is needed for chromatic numbers.)
(2) Colour x by the coset p(x) + Gamma in L/Gamma: [L : Gamma] colours.
(3) Choose r with U < r^2 < Lw (possible since U < Lw), so diam(V) <= sqrt(U) < r < sqrt(Lw).
Let x, x' have the same colour. If p(x) = p(x') = q, both lie in V + q, so |x - x'| <= diam(V) < r. Otherwise
v := p(x) - p(x') is in Gamma \ {0}, x in V + p(x), x' in V + p(x'), so |x - x'| >= dist(V + p(x'), V + p(x)) =
dist(V, V + v) = D(v) >= sqrt(Lw) > r. So no two points of one colour are at distance exactly r. Scaling by 1/r gives a
colouring of R^n with [L : Gamma] colours with no monochromatic pair at distance 1. []

(SPEC14 states it as "diam(V) < min_v D(v)"; the minimum exists because by (A4) only finitely many v have D(v) below any
bound, but with the explicit U < Lw the minimum is not even needed. Equivalent.)

---------------------------------------------------------------------------------------------------------------------
## Lemma B (Delaunay bound for K12)

Data: finitely many listed centres z (each of a type with squared radius r2(z)), P_z := {p in K12 : |p - z|^2 = r2(z)}.
Hypotheses (checked by the lead, not by me): (i) no p in K12 with |p - z|^2 < r2(z); (ii) P_z affinely spans R^12;
(iii) listed centres pairwise distinct mod K12; (iv) sum_z vol(conv P_z) = covol(K12).
Cells: C_{z,k} := conv(P_z) + k = conv(P_{z} + k), centre z + k, for listed z and k in K12. By lattice invariance,
(i) and (ii) hold for z + k with P_{z+k} = P_z + k.

**Claim 1 (interiors disjoint).** For (z1,k1) != (z2,k2), the centres w1 = z1 + k1, w2 = z2 + k2 differ: if z1 = z2 then
k1 != k2; if z1 != z2 then w1 = w2 would give z1 = z2 mod K12, contradicting (iii). Put pow_i(y) := |y - w_i|^2 - r2_i.
Then pow_2(y) - pow_1(y) = 2 y.(w1 - w2) + |w2|^2 - |w1|^2 - r2_2 + r2_1 is affine in y and non-constant since w1 != w2;
H := {pow_2 - pow_1 = 0} is a hyperplane. A vertex p of C_1 satisfies pow_1(p) = 0 and, by (i) for w2, pow_2(p) >= 0,
so (pow_2 - pow_1)(p) >= 0; the affine function is >= 0 on all of C_1 = conv(vertices). Symmetrically it is <= 0 on C_2.
The interior of a set contained in a closed half-space lies in the open half-space, so int C_1 is in {> 0} and int C_2
in {< 0}: disjoint. (In particular distinct (z,k) give distinct cells.) []

**Claim 2 (covering).** The family {C_{z,k}} is locally finite (finitely many listed z, each cell has diameter
<= 2 sqrt(r2) <= 2 sqrt(Rd2), and a bounded set meets only finitely many translates by K12), so its union C is closed.
Two distinct cells have disjoint interiors, hence (convex) their intersection lies in a hyperplane and is a null set.
Let F be a half-open fundamental parallelepiped of K12. Then
vol(C cap F) = sum_{z,k} vol(C_{z,k} cap F) = sum_z sum_k vol(conv P_z cap (F - k)) = sum_z vol(conv P_z) = covol = vol F
by (iv) (countable additivity up to null overlaps; the F - k tile R^12). So F \ C is null; the open set R^12 \ C is
K12-periodic, hence a countable union of null translates of F \ C, hence null; an open null set is empty. []

**Claim 3.** If y is in conv(P_z) (any cell, centre w := z + k, squared radius r2), then
f(y) <= r2 - |y - w|^2. Proof: y = sum l_i p_i with l_i >= 0, sum l_i = 1, p_i in P_w. Then
sum l_i |y - p_i|^2 = sum l_i |(y - w) - (p_i - w)|^2 = |y - w|^2 - 2 (y - w).(sum l_i (p_i - w)) + sum l_i r2
= |y - w|^2 - 2|y - w|^2 + r2 = r2 - |y - w|^2, and f(y) <= min_i |y - p_i|^2 <= this weighted mean. []
(Claim 3 does not need (i).)

**Deduction.** DH := {deep listed centres} + K12, Rd2 := r2 of the deep type, Rs2 := max r2 over the other types,
g(r) := max(Rd2 - r^2, Rs2) for r >= 0. For every y in R^12: f(y) <= g(dist(y, DH)).
Proof: by Claim 2, y lies in some cell with centre w. If the cell is deep, w is in DH, so by Claim 3
f(y) <= Rd2 - |y - w|^2 <= Rd2 - dist(y, DH)^2 <= g(dist(y, DH)). Otherwise f(y) <= r2(w) - |y - w|^2 <= r2(w) <= Rs2
<= g(dist(y, DH)). [] Consequently R(K12)^2 <= Rd2. g is continuous and non-increasing (strictly decreasing on
[0, r_s], constant Rs2 on [r_s, oo), r_s := sqrt(Rd2 - Rs2) = sqrt(44/75) ~ 0.7659), and Rs2 <= g <= Rd2.

---------------------------------------------------------------------------------------------------------------------
## Lemma C (two-layer bound)

**Setting.** M := K12 x {0} + Z (c, tau) in R^12 x R (c in R^12 in K coordinates, tau > 0, tau2 = tau^2), the norm on
R^12 x R being |y|^2 + h^2. delta >= 0 with delta <= dist(c, DH - DH).

**phi.** For reals A, B put phi(A, B) := max_{h in [0, tau]} min(A + h^2, B + (tau - h)^2).
(a) phi is non-decreasing in A and in B (pointwise max of min of non-decreasing functions of (A,B)); phi(A,B) = phi(B,A)
(substitute h -> tau - h).
(b) Closed form. u(h) = A + h^2 increases and w(h) = B + (tau - h)^2 decreases on [0, tau]; u - w = A - B - tau2 + 2 tau h
is strictly increasing with zero h* = (B - A + tau2)/(2 tau).
 - If 0 <= h* <= tau, i.e. |B - A| <= tau2: phi = u(h*) = A + (B - A + tau2)^2/(4 tau2)
   = (A + B)/2 + tau2/4 + (A - B)^2/(4 tau2).
 - If h* < 0 (B - A < -tau2): u > w on [0, tau], phi = max w = w(0) = B + tau2 (< A).
 - If h* > tau (B - A > tau2): u < w, phi = u(tau) = A + tau2 (< B).
 SPEC14 gives A resp. B in the two outer cases: these are over-estimates (B + tau2 < A, A + tau2 < B), so SPEC14's
 formula is a valid upper bound (and is continuous and still monotone), only conservative. Irrelevant here: all
 arguments lie in [Rs2, Rd2], and Rd2 - Rs2 = 44/75 < tau2 = 73/20, so only the middle case occurs.

**Statement.** R(M)^2 <= Bnd(delta, tau2) := sup { phi(g(r1), g(r2)) : r1, r2 >= 0, r1 + r2 >= delta }.

**Proof.** Let x = (y, h') in R^13. Choose an integer j with j tau <= h' <= (j+1) tau; put y' = y - j c, h = h' - j tau
in [0, tau]. For k in K12, (k + j c, j tau) and (k + (j+1) c, (j+1) tau) are in M, at squared distances
|y' - k|^2 + h^2 and |y' - c - k|^2 + (tau - h)^2 from x. Minimising over k:
dist(x, M)^2 <= min(f(y') + h^2, f(y' - c) + (tau - h)^2).
Let r1 = dist(y', DH), r2 = dist(y' - c, DH) (attained, DH is a discrete closed set: d1, d2 in DH with |y' - d1| = r1,
|y' - c - d2| = r2). Then c - (d1 - d2) = (y' - d1) - (y' - c - d2) has norm <= r1 + r2, and d1 - d2 is in DH - DH, so
r1 + r2 >= dist(c, DH - DH) >= delta. By Lemma B, f(y') <= g(r1), f(y' - c) <= g(r2), so
dist(x, M)^2 <= min(g(r1) + h^2, g(r2) + (tau - h)^2) <= phi(g(r1), g(r2)) <= Bnd. x was arbitrary. []

**Admissible delta.** Every deep centre z satisfies G12 z in Z^12 (checked exactly, CHECK.md), i.e. z.k in Z for all k
in K12, so z is in K12* := {x : x.k in Z for all k in K12} = G12^{-1} Z^12 (K coordinates). K12 is in K12* (G12 is
integral), so DH is in K12*, and DH - DH is in K12* (a group). Hence dist(c, DH - DH) >= dist(c, K12*) and any
delta <= dist(c, K12*) is admissible. Note dist(c, K12*)^2 = min_{m in Z^12} (G12 c - m)^T G12^{-1} (G12 c - m),
and G12 c_l = G[0..11][l] is simply the l-th column of the Gram matrix.
(Using K12* instead of DH - DH can only lose; conservative.)

**Reduction to r1 + r2 = delta.** If r1 + r2 >= delta, put r1' = min(r1, delta), r2' = delta - r1'; then 0 <= r1' <= r1,
0 <= r2' <= r2 (if r1 >= delta, r2' = 0; else r2' = delta - r1 <= r2). g non-increasing and phi non-decreasing give
phi(g(r1), g(r2)) <= phi(g(r1'), g(r2')). Since the segment {r1 + r2 = delta} is part of the feasible set,
Bnd = max_{r1 in [0, delta]} phi(g(r1), g(delta - r1)) (a max: continuous function on a compact interval).

**Partition bound (SPEC14's evaluation).** For 0 = a_0 < ... < a_K = delta and r1 in [a_k, a_{k+1}]:
g(r1) <= g(a_k), delta - r1 >= delta - a_{k+1} so g(delta - r1) <= g(delta - a_{k+1}); hence
Bnd <= max_k phi(g(a_k), g(delta - a_{k+1})). Bnd is non-increasing in delta (the feasible set shrinks), so a
rational delta0 <= dist(c, K12*) is admissible and gives an upper bound. All correct.

**C.4 Exact closed form (my addition; makes the partition unnecessary).** Assume Rd2 - Rs2 <= tau2 and delta^2 < tau2.
On the segment, A = g(r1), B = g(r2) are in [Rs2, Rd2], so the middle formula applies.
 - Region (a): r1, r2 <= r_s. Then A = Rd2 - r1^2, B = Rd2 - r2^2. With s = r1 - r2: r1^2 + r2^2 = (delta^2 + s^2)/2,
   (A - B)^2 = (r2^2 - r1^2)^2 = s^2 delta^2, so
   phi = Rd2 - delta^2/4 + tau2/4 - (s^2/4)(1 - delta^2/tau2) <= Rd2 - delta^2/4 + tau2/4,
   with equality at s = 0 (r1 = r2 = delta/2), which lies in region (a) iff delta^2 <= 4 (Rd2 - Rs2).
 - Region (b): some r_i > r_s, say (by symmetry of phi) r2. Then B = Rs2, A <= Rd2 and
   phi <= phi(Rd2, Rs2) = (Rd2 + Rs2)/2 + tau2/4 + (Rd2 - Rs2)^2/(4 tau2).
 Hence Bnd <= max(Rd2 - delta^2/4 + tau2/4, phi(Rd2, Rs2)), with the first value attained when
 delta^2 <= 4 (Rd2 - Rs2). With the data (Rd2 = 8/3, Rs2 = 52/25 or 56/27, tau2 = 73/20, delta^2 = 2351/3600) all
 conditions hold and the first value is the larger (3.41590 vs 3.30941 resp. 3.30692), so
 **Bnd = Rd2 - delta^2/4 + tau2/4 = 49189/14400 exactly**, independent of Rs2, and only delta^2 (rational) enters.

---------------------------------------------------------------------------------------------------------------------
## Lemma D (strip lemma, 14-dimensional setting)

**Layer.** pi(b_i) = 0 for i <= 12, so Lambda := pi(L) = Z u + Z v, u = pi(b_13), v = pi(b_14), with Gram equal to the
Schur complement S = G_22 - G_21 G12^{-1} G_12 (the Gram of the components of b_13, b_14 orthogonal to K_R).
Exactly S = tau2 [[1, -1/2], [-1/2, 1]], tau2 = 73/20 (CHECK.md). So |u|^2 = |v|^2 = tau2, u.v = -tau2/2 (angle 120
degrees), |u + v|^2 = tau2 + tau2 - tau2 = tau2, |u - v|^2 = 3 tau2 = 219/20.
**Sign convention: the short third edge is u + v, i.e. l3 = b_13 + b_14** (b_13 - b_14 projects to the long diagonal
of norm 3 tau2 and is NOT an edge). SPEC14 is right; consistent with prestige-geo SPEC.md's b_9 - e b_10 with e = -1.
S is nonsingular, so L cap K_R = K (a lattice vector with n_13 u + n_14 v = 0 has n_13 = n_14 = 0) and Lambda is a
lattice (triangular, side tau).

**Delaunay triangles of Lambda.** The parallelogram {s u + t v : s, t in [0,1]} splits along its short diagonal u + v into
T1 = conv{0, u, u+v} (edge vectors u, v, u+v) and T2 = conv{0, v, u+v} (edge vectors v, u, u+v); both equilateral of side
tau; their Lambda-translates cover R^2. Every edge has direction u, v or u + v.

**Inradius fact.** For a point P of an equilateral triangle of side tau, the distances to the three edge lines sum to
the height tau sqrt(3)/2 (Viviani: split T into the three triangles P-edge and add areas), so the smallest is
<= tau/(2 sqrt 3), squared <= tau2/12.

**Statement.** R(L)^2 <= max_{l in {b13, b14, b13+b14}} R(M_l)^2 + tau2/12, M_l := K + Z l (rank 13).

**Proof.** Let x in R^14. pi(x) lies in some Delaunay triangle; pick an edge line E = pi(p) + R pi(l) of it with
dist(pi(x), E)^2 <= tau2/12, where l is the edge direction and p in L with pi(p) an endpoint of the edge (exists since
pi(L) = Lambda). Let A := p + span_R(K, l) (dimension 13). A contains p + K_R = pi^{-1}(pi(p)) and pi(A) = E, so
A = pi^{-1}(E) = E + K_R (in the orthogonal decomposition R^14 = K_R + K_R^perp). Writing x = x_K + x_perp,
dist(x, E + K_R)^2 = min_{k, e} |x_K - k|^2 + |x_perp - e|^2 = dist(pi(x), E)^2 <= tau2/12. Let y be the orthogonal
projection of x on A. y - p lies in span_R(M_l), so some q' in M_l has |y - p - q'| <= R(M_l); q := p + q' is in L.
x - y is orthogonal to A - A, which contains y - q, so |x - q|^2 = |x - y|^2 + |y - q|^2 <= tau2/12 + R(M_l)^2. []

**M_l is a Lemma C lattice.** Decompose l = l_K + l_perp, l_K in K_R, l_perp = pi(l). l_K = sum c_i b_i is
characterised by b_i.(l - l_K) = 0 (i <= 12), i.e. G12 c = G[0..11][l], c_l = G12^{-1} G[0..11][l]; c_{b13+b14} =
c_13 + c_14 by linearity. |l_perp|^2 = G[l][l] - c_l^T G12 c_l = tau2 for all three l (checked exactly). The map
K_R + R l_perp -> R^12 x R, k + t l_perp -> (k, t tau) is an isometry taking M_l onto K12 x {0} + Z (c_l, tau).
So R(M_l)^2 <= Bnd(delta_l, tau2) with delta_l = dist(c_l, K12*).

**Conclusion of the chain.** diam(V)^2 = 4 R(L14)^2 <= U0 := 4 (max_l Bnd(delta_l, tau2) + tau2/12).
With delta_l^2 = 2351/3600 for all three l (CHECK.md) and C.4:
U0 = 4 Rd2 - delta^2 + 4 tau2/3 = 32/3 - 2351/3600 + 73/15 = **53569/3600 = 14.880277...** <= U = 149/10 = 53640/3600;
margin 71/3600 = 0.019722.

---------------------------------------------------------------------------------------------------------------------
## Issues found in SPEC14.md (ranked; none affects the bound)

1. **Inconsistent Rs2.** The "Data" section says "Rs2 := max r2 over the other types (claimed 56/27)", but the types include
   r2 = 52/25 > 56/27, and the format section (correctly) says "Rs2 = 52/25 (largest non-deep r2)". The definition is
   right, the parenthetical value 56/27 is wrong. Does NOT matter: U0 is independent of Rs2 for Rs2 up to ~2.33492
   (C.4); U0 = 53569/3600 for both 56/27 and 52/25. A verifier that hard-coded 56/27 would be wrong in principle,
   harmless in value.
2. **phi outer branches conservative.** SPEC14's phi returns A (resp. B) when B - A < -tau2 (resp. > tau2); the true value
   is B + tau2 (resp. A + tau2), strictly smaller. Valid upper bound, continuous, monotone. Never active here
   (|A - B| <= 44/75 < tau2). Does not matter.
3. **"g is decreasing"**: g is only non-increasing (constant = Rs2 for r >= sqrt(Rd2 - Rs2)). The argument only needs
   non-increasing. Cosmetic.
4. **Lemma D cites prestige-geo/chrom/SPEC.md "proved there"**: that proof is written for dimension 10 (K of rank 8), but the
   argument is dimension-free; I re-proved it above for K of rank 12 with the 2-dim triangular layer. Fine.
5. **Lemma A wording** "diam(V) < min D(v)": the min exists (finiteness via (A4)), but the proof should (and the
   Conclusion section does) use the uniform gap U < Lw. Fine.
6. **README "U0 = 14.8806"**: the exact sup is 53569/3600 = 14.88028; 14.8806 matches a partition upper bound (my K = 4096
   uniform partition with rational delta0 gives U0 <= 14.88060). Both <= 14.9. Cosmetic.
7. **Lemma C hypothesis uses dist(c, DH - DH); the evaluation uses dist(c, K12*)** (smaller or equal). Conservative; the
   inclusion DH in K12* is what is needed and is checked exactly.

No defect found that invalidates any lemma. The chain Lemma B (tiling, input) -> C -> D -> A is complete given:
the lead's verification of (i)-(iv) for the tiling, and the separation certificate (D(v)^2 >= Lw = 77/5 for all nonzero
v in Gamma14 with the cutoff 61), which is outside this review.
