# Certificate formats for chrom/ (fixed by the orchestrator 17:25 PT; producers and the verifier both follow this file)

All lattice data are in LATTICE COORDINATES: a lattice L of rank n is given by the rational Gram matrix `gram` (n x n, entries as strings "p/q" or "p") of a basis b_1..b_n. A lattice vector is an integer list c (x = sum c_i b_i). Inner products are c^T G c'. Nothing irrational appears anywhere.

## 1. Covering-radius certificate `NAME.covrad.json` (+ vertex file)
```
{ "n": 9,
  "gram": [["p/q", ...], ...],
  "facets": [[h_1..h_n], ...],          # lattice vectors h; the polytope is P = {x : 2 x.h <= h.h for all listed h}
  "symmetry": [ [[...n x n integers...]], ... ],   # optional. Each M is an integer matrix with M^T G M = G (acts on coordinate columns c -> M c)
                                                   # and must permute the facet list. Put -I here explicitly if it is used.
  "vertices_file": "NAME.vertices.txt",  # may be xz-compressed (NAME.vertices.txt.xz)
  "R2_upper": "p/q" }                     # claimed: max over P of |x|^2 <= R2_upper
```
Vertex file: one vertex per line, `D c_1 ... c_n` (integers, D > 0): the point with lattice coordinates c_i / D. If "symmetry" is present the file needs at least one representative per orbit; the verifier closes the list under the group generated.
Because P contains the Voronoi cell V of L for ANY finite set of lattice vectors h, max_P |x|^2 >= R(L)^2: the verifier does not need to know that the facets are Voronoi-relevant or complete; it needs (a) every listed point is in P, (b) the list contains ALL vertices of P (completeness), (c) every listed |x|^2 <= R2_upper.

## 2. Separation certificate `NAME.dcert.json`
```
{ "n": 10, "gram": [...],
  "sub": [[...], ...],     # n integer rows: a basis of the sublattice G in L-coordinates
  "index": 28812,          # |det sub|
  "U": "p/q",              # the diameter^2 bound this certificate is used with (diam^2 = 4 R^2 <= U must come from part 1)
  "Lw": "p/q",             # claimed: D(v)^2 >= Lw for all nonzero v in G, where D(v) = 2 dist(v/2, V)
  "cutoff": "p/q",         # rational with cutoff >= (sqrt(Lw)+sqrt(U))^2; vectors with |v|^2 >= cutoff need no certificate (D(v) >= |v| - diam)
  "certs": [ {"v": [...], "mu": [ [[h_1..h_n], "p/q"], ... ]}, ... ] }   # one entry for v or -v, for every nonzero v in G with |v|^2 < cutoff
```
Check of one entry: mu_h >= 0; w = sum mu_h h; beta = sum mu_h (h.h)/2; t = w.(v/2) - beta; require t > 0 and (2t)^2 >= Lw * (w.w). (V lies in every half-space 2x.h <= h.h, so w.x <= beta on V, so dist(v/2, V) >= t/|w|.) The verifier ENUMERATES all nonzero v in G with |v|^2 < cutoff itself and requires an entry for each (up to sign).

## 3. Claim file `claim_K.json` (dimension 10 with the strip reduction)
```
{ "colours": 28812, "n": 10, "gram": [...], "sub": [...],
  "decomposition": { "K": [[...], ...8 rows], "l": [[...],[...]] },   # integer vectors of L10; K spans the 8-dim base sublattice, l_1, l_2 complete it to a basis of L10
  "covrad": ["M1.covrad.json", "M2.covrad.json", "M3.covrad.json"],   # for M_i = K + Z l_i (l_3 = l_1 - l_2 or l_1 + l_2, whichever projects to a minimal layer vector), Gram of (K rows, l_i)
  "dcert": "NAME.dcert.json" }
```
Verifier: (K, l_1, l_2) is a basis of L10 (integer matrix of determinant +-1); the projections of l_1, l_2 orthogonal to span(K) have Gram matrix s2 * [[1, e/2],[e/2, 1]] with e = +-1 (exact Schur complement), so the layer lattice is triangular with side^2 = s2; then by the strip lemma (SPEC.md) R(L10)^2 <= max_i R(M_i)^2 + s2/12, U := 4 * (max_i R2_upper(M_i) + s2/12); the dcert must carry this U (or a larger one) and Lw > U. A file may reuse one covrad certificate for several M_i if it supplies an integer unimodular matrix T with T^T G_i T = G_1 ("isometry": [[...]]).
A direct 10-dim covering-radius certificate (part 1 with n = 10) may replace the strip reduction: then U := 4 * R2_upper.
