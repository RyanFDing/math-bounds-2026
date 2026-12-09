# SPEC (fixed wording): chi(R^10) <= 21609 and chi(R^10) <= 28812

Written 2026-12-09 by run review2 as a corrected version of `prestige-geo/chrom/SPEC.md`. The file `prestige-geo/` was not edited.
Changes from the original, and why:
- **Completeness (review/REVIEW.md issue 2).** The original said "the Normaliz and PPL vertex sets must agree", but the global PPL run never finished. The proof now names the argument that is actually used: adjacency closure, with the lemma below (vertex graphs of polytopes are connected, Balinski). Independent global enumerations are listed as corroboration, not as the proof.
- **Both claims in one file.** The original SPEC covers only 28812 (strip route). The 21609 record uses the direct route (a 10-dimensional covering-radius certificate). Its statement was only in `records/chrom/README.md`. It is now §3.
- **Unused remark removed (REVIEW issue 4).** "kernel(pi) ∩ L10 = K" is not needed. It is still true, because b1..b10 is a basis.
- **"Exact covering radius" (REVIEW issue 8).** Only the upper bound max_P |x|^2 >= R(L)^2 is needed. Calling it the *exact* covering radius also needs P = Vor(L). For 28812/L9 this was shown (H = all Voronoi-relevant vectors, review/indep). For 21609/L10 it is corroborated by the Delaunay enumeration of review2 (§3.3), which never uses H.
- **diam.** Only diam(V) <= 2 max_{x in V} |x| is used, and that holds for any centrally symmetric V. The original "diam(V) = 2R" is true but not needed.

All lattice data are in lattice coordinates, as in `prestige-geo/chrom/FORMATS.md`. L is given by a rational Gram matrix G of a basis b_1..b_n, and points are written as coordinate vectors.

## 1. Colouring lemma
Let L be a lattice in R^n with Voronoi cell V = {x : |x| <= |x - h| for all h in L} (closed, convex, centrally symmetric), and let M <= L be a sublattice of finite index. Suppose diam(V) <= delta. For v in L define D(v) = dist(V, V + v). If D(v) > delta for every v in M \ {0}, then chi(R^n) <= [L : M].

Proof. Since V - V = 2V (V convex and symmetric), D(v) = min_{z in 2V} |v - z| = 2 dist(v/2, V). The function D is continuous. D(v) >= |v| - diam(V), so only finitely many v have D(v) <= 2 delta, and therefore m := min_{v in M\{0}} D(v) > delta exists. Pick a measurable fundamental domain V' with int(V) ⊆ V' ⊆ V. The translates V' + p (p in L) tile R^n. Colour each x in V' + p by the coset p + M. Two points of the same colour lie either in one tile, at distance <= diam(V) <= delta, or in tiles p ≠ p' with p - p' in M \ {0}, at distance >= D(p - p') >= m. Pick r with delta < r < m. Then no two points of one colour are at distance r. Scaling by 1/r gives a colouring of R^n with [L : M] colours and no monochromatic pair at distance 1. []

## 2. Upper bound on diam(V) through a polytope P ⊇ V
For any finite set H ⊂ L \ {0}, define P = {x : 2 x.h <= h.h for all h in H}. Then P ⊇ V, because each half-space contains V. If P is bounded, then max_V |x| <= max_P |x| = max over the vertices of P of |x|. Since V is symmetric, diam(V) <= 2 max_V |x|. Hence diam(V)^2 <= 4 max_{vert P} |x|^2. This holds whether or not H is the set of Voronoi-relevant vectors.

**Completeness lemma (adjacency closure).** Let P = {x : a_i.x <= b_i, i in I} and let X be a nonempty finite set of points such that:
(a) every x in X is a vertex of P: x is in P, and the constraints tight at x have rank n;
(b) for every x in X and every extreme ray d of the tangent cone T_x = {d : a_i.d <= 0 for i tight at x}, the step lambda = min_{i : a_i.d > 0} (b_i - a_i.x)/(a_i.d) is finite and x + lambda d is in X.
Then P is bounded and X = vert(P).

Proof. P has a vertex, so P is pointed. The edges (1-faces) of P containing a vertex x are exactly the sets {x + s d : 0 <= s <= lambda(d)}, one for each extreme ray d of the tangent cone T_x (with lambda = infinity for an unbounded edge). If rec(P) ≠ {0}, then some vertex has an unbounded edge. The graph made of the vertices and bounded edges of a pointed polyhedron is connected. Condition (b) rules out unbounded edges at vertices in X, and X is closed under this graph's adjacency. By connectivity, X = vert(P). No vertex has an unbounded edge, so rec(P) = {0} and P is bounded. (For a polytope this is Balinski's theorem in its weakest form: the vertex graph is connected.) []

The arithmetic of (a) and (b) is exact (integers and rationals). A hash-based membership test for "x + lambda d in X" needs a collision argument; see §3.2.

## 3. chi(R^10) <= 21609 (direct route)
### 3.1 Data
`prestige-geo/chrom/lattice_21609.json`: L10 has Gram matrix G. Rows 1-8 are an E8 basis with minimal norm 3, written as a Z[w]-module (u_i, w u_i). Row 9 is (c, a) with a = 23/20, and row 10 is w(c, a). M = G10 is spanned by the integer rows "sub", so [L10 : G10] = |det sub| = 21609 = 7^4 * 9.

### 3.2 Covering radius bound
H is the 1614 lattice vectors of `covrad/outL10_21609/L10_21609.facets.json`, and P = {c : 2 c^T G h <= h^T G h, h in H}. Claim: the vertex set of P has 12,210,822 elements, and max over vert(P) of c^T G c = R2 := 157285879/91411200. By §2, diam(V)^2 <= 4 R2 = 157285879/22852800 < U := 69/10.

Proof of completeness: apply the lemma of §2 to the BFS list X (`chrom/verify/bfs_vertices.py`; file sha256 9b2f1816…bd).
- (a) is checked exactly for every listed point by `chrom/verify2/verify_direct.py` (B2: in P; B4: tight rank 10).
- (b) is checked by `chrom/verify2/complete_check2.py` (137,494,668 directed edges, 0 missing, 0 unbounded). Its membership test uses a 128-bit hash. A false "present" needs a collision between a missing endpoint and one of the 12.2M listed points. Against a fixed list, that chance is about 2^-128 * 1.2e7 per query, so about 2^-128 * 1.7e15 in total. This is negligible, but it is a probabilistic step. The review2 Delaunay enumeration (§3.3) uses no hashing.

Independent corroboration (run review2; details in `review2/REVIEW.md`):
- (i) A Delaunay-tiling enumeration that does not use H or the BFS (`review2/delaunay/deltile.py`, every cell rechecked exactly by `review2/delcheck/`). It finds 1,060,476 Delaunay cell classes mod L10, with sum of 10! vol = 10! exactly, so no class is missing. Their Vor(0) vertices form the same set of 12,210,822 points, with max |x|^2 = 157285879/91411200. Since vert(P) = vert(Vor(L10)), we get P = Vor(L10): H is exactly the set of Voronoi-relevant vectors, and R2 is the exact squared covering radius.
- (ii) Rerunning the BFS with 4 workers reproduces the vertex file byte for byte (sha256 9b2f1816…bd).
- (iii) A global reverse-search vertex enumeration with lrs on the same 1614 inequalities finds vertices = 12,210,822 and rays = 0, and its vertex set is identical (`review2/lrs/LRS.md`).

### 3.3 Separation
Lw := 139/20 > U = 69/10. For every nonzero v in G10 with |v|^2 < 28, `chrom/dcert/dcert_21609.json` holds a certificate (mu_h >= 0, lattice vectors h). With w = sum mu_h h, beta = sum mu_h h.h/2 and t = w.v/2 - beta, it satisfies t > 0 and (2t)^2 >= Lw |w|^2. Then D(v)^2 = 4 dist(v/2, V)^2 >= 4 t^2/|w|^2 >= Lw, because V ⊆ {x : w.x <= beta}. There are 189 such v up to sign, and min certified D^2 = 7. For |v|^2 >= 28: D(v) >= |v| - 2 max_V|x| >= |v| - sqrt(U), and 28 >= (sqrt Lw + sqrt U)^2 = 13.85 + 2 sqrt(47.955) ~ 27.700. So D(v)^2 >= Lw > U >= diam(V)^2 for all v in G10 \ {0}.

### 3.4 Conclusion
By §1 with delta = sqrt(U): chi(R^10) <= 21609.

## 4. chi(R^10) <= 28812 (strip route; unchanged mathematics)
Data: `lattice_28812.json`, with K = span_Z(b_1..b_8) and pi the orthogonal projection onto K^perp. pi(L10) is a triangular lattice of side^2 s2 = 361/400 (exact Schur complement).

**Strip lemma.** R(L10)^2 <= max_l R(M_l)^2 + s2/12, where M_l = K + Z l for l in {b_9, b_10, b_9 - e b_10}. The proof is as in the original SPEC.md (§"Diameter bound"). It uses only the inradius s/(2 sqrt 3) of an equilateral triangle of side s, the fact that dist(x, A) = dist(pi(x), E) for A = p + span_R(M_l), and Pythagoras. The three M_l are isometric via the integer matrix W in `W_isometry.json` (W^T G W = G). So max_l R(M_l)^2 = R(L9)^2 with L9 = M_{b_9}.

**Covering radius of L9.** H is 692 vectors and P is as in §2. Completeness by the lemma of §2 (adjacency closure: `chrom/verify/adjacency_closure.py`, and, without PPL, `review/lead/adj_noppl.py` on branch cloud-review). Corroborated by the global lrs enumeration (review/indep, identical 1,031,456 vertices) and by the review2 Delaunay enumeration. max |x|^2 = 32730481/20793600. U = 4(32730481/20793600 + s2/12) = 34294333/5198400 < Lw = 33/5. The 165 certificates in `dcert_28812.json` give D^2 >= 7, and cutoff 27 >= (sqrt Lw + sqrt U)^2 ~ 26.394. Since H is exactly the set of Voronoi-relevant vectors of L9 (review/indep task 4), 32730481/20793600 is the exact R(L9)^2, but the bound does not need this.
