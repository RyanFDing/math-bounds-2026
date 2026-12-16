# Vertices of the Voronoi-cell bound polytope for L10_28812 (chi(R^11) <= 115248)

These files let anyone recheck the 10-dimensional step of the bound chi(R^11) <= 115248:
the exact squared covering radius R(L10_28812)^2 = 24660631/15595200.
The bound uses a 10-dimensional lattice L10_28812 (index 28812). Its Voronoi cell lies inside the polytope

    P = { x in R^10 : 2 x^T G h <= h^T G h  for all h in H },

where G is the Gram matrix and H is the list of 1626 facet vectors in `L10_28812.covrad.json`.
P has 11,416,296 vertices. The largest value of x^T G x over them is 24660631/15595200.
That value bounds R(L10_28812)^2 from above.

## Files

| file | what |
|---|---|
| `orbit_reps.txt.xz` | the 1,902,716 orbit representatives, one vertex per line (xz, 23,185,364 bytes; 162,965,383 bytes unpacked) |
| `L10_28812.covrad.json` | Gram matrix `gram` (10x10, exact rationals as strings) and the 1626 `facet_vectors` H, lattice coordinates |
| `W_isometry.json` | the 10x10 integer matrix W. W is an isometry of G (W^T G W = G) with W^2 + W + I = 0, and it permutes H |
| `check_vertices.py` | expands the orbits, recomputes the hash below, and checks the list exactly (python3 + numpy) |

File hashes: sha256 of `orbit_reps.txt.xz` is d418b7a1448b8d2b899e53fe4b037b855ed7725eb7e530a1ae2da389b7b8b8a5;
sha256 of the unpacked text is 295e470cfd69b6cbf2f26b52827b89f7cfcfb3ba252e7bab8bbbeda35c9901ae.
`L10_28812.covrad.json` and `W_isometry.json` are unchanged copies of the files used by the proof
(`chromatic/chrom/covrad/outL10_28812/L10_28812.covrad.json` and `chromatic/chrom/W_isometry.json` in this repository).

## Row format

Each line has 11 integers: `D c1 c2 ... c10`. It is the point x = (c1, ..., c10) / D in lattice coordinates,
the coordinates in the basis whose Gram matrix is `gram`.

- Lowest terms: D > 0 and gcd(D, c1, ..., c10) = 1, so every point has exactly one row.
- Symmetry: C6 = <W, -I> acts on P (W and -I are isometries that permute H). Every vertex orbit has exactly 6 members:
  (D, C), (D, -C), (D, W C), (D, -W C), (D, W^2 C), (D, -W^2 C), where C = (c1..c10) is a column vector.
- Representative: each line is the lexicographically smallest of those 6 rows, comparing the integer tuples (D, c1, ..., c10).
- Order: lines are sorted lexicographically as signed integer tuples.

Counts: 1,902,716 representatives x 6 = 11,416,296 vertices, all distinct.

## Canonical hash of the full vertex set

    74d045c641caee9f3c13ff05b754f82932e7e70fb1e7ce65c6fb64d22ac73686

How to recompute it:
1. Expand every representative to its 6 rows (D, +-W^k C), k = 0, 1, 2. Rows stay in lowest terms.
2. Sort all 11,416,296 rows lexicographically as tuples of signed integers (D first). This is the order `numpy.unique(X, axis=0)` gives.
3. Write each row as 11 signed 64-bit little-endian integers (88 bytes per row), with no separators, in that order.
4. sha256 of those 1,004,634,048 bytes.

This hash was obtained by two independent enumerations: an exact breadth-first search on the vertex graph of P modulo C6,
and lrs/mplrs reverse search on the same 1626 inequalities. Both gave identical sets (review3, 2026-12-10).
The file here was regenerated on 2026-12-15 by rerunning the review3 BFS (`reviews/review3/closure/own_bfs.py`), and its expansion reproduces the hash exactly.

## Running the check

    python3 check_vertices.py          # run from this folder, or pass the folder as the argument

Needs python3 and numpy. It needs about 3.5 GB of memory and takes about a minute. It checks:
- every row is in lowest terms with D > 0;
- W is an isometry of G, W^2 + W + I = 0, W permutes H and H = -H, so P is C6-invariant;
- every representative satisfies all 1626 inequalities of P exactly (integer arithmetic), so its whole orbit lies in P;
- the 6 images of every representative are distinct and no two orbits share a point (11,416,296 distinct rows);
- the sha256 above;
- exact max of x^T G x = 24660631/15595200 (float prefilter, then exact fractions), attained by 51 representatives = 306 vertices.

It ends with `ALL CHECKS PASS`.

This list does not prove by itself that every vertex of P is listed (completeness). Completeness comes from the two independent
enumerations above (BFS from one vertex on a connected vertex graph, and lrs reverse search) agreeing exactly.
An outsider can recheck it by running any vertex enumerator (for example lrs) on P and comparing hashes.
