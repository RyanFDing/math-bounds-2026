# chi(R^10) <= 28812 — proved (computer-assisted), verified 2026-12-07 05:40 PT

Previous proven upper bound 45619 (Ivanov-Glushkova, arXiv 2609.20436); their repository github.com/ivaleo/Chromatic (last commit 2026-09-16,
re-checked 12-07 05:30 PT) lists 28812 only as a numeric candidate ([Ч], "strip certificate" in floating point). The construction is theirs
(A2 layer over E8 with sublattice (3+w)E8, layer scale 19/20, offset rationalised to multiples of 1/24 in the E8 basis); the exact proof is new.
Gain: 45619 -> 28812 = -16807 (-36.8%); share of the gap to the lower bound 729 (Davies 2026): 37.4%.

Proof chain (statements in `chrom/SPEC.md`):
1. Colouring lemma: diam(Vor(L10)) < min over nonzero v in G10 of dist(V, V+v) => chi(R^10) <= [L10:G10] = 28812.
2. Strip lemma (proved in SPEC.md): R(L10)^2 <= R(L9)^2 + s2/12, s2 = 361/400 (exact Schur complement), the three edge lattices are isometric via the Eisenstein isometry W.
3. R(L9)^2 <= 32730481/20793600 (= exact covering radius): polytope P from 692 lattice vectors contains Vor(L9); its 1,031,456 vertices (Normaliz, exact)
   are all vertices of P (verify2 B2/B4), the list is complete (adjacency closure: every edge from every vertex, 10,416,756 edges, lands in the list:
   `chrom/verify/adjacency_closure.py`, logs `chrom/verify/adj_L9_w*.json`), max |x|^2 = 32730481/20793600 exactly (verify2 B5).
   So diam^2 <= U = 4(R2 + s2/12) = 34294333/5198400 ~ 6.5971.
4. Separation: all 165 (up to sign) nonzero v in G10 with |v|^2 < 27 have exact dual certificates with D(v)^2 >= 7 (> Lw = 33/5 > U);
   |v|^2 >= 27 >= (sqrt Lw + sqrt U)^2 needs none. File `chrom/dcert/dcert_28812.json`.
Checkers: (a) producer exact checks (`chrom/dcert/make_dcert.py`; Normaliz `chrom/covrad/covrad.py`); (b) independent verifier written from SPEC/FORMATS only
by a separate agent, rerun by the orchestrator 05:38 PT: `python3 chrom/verify2/verify_all.py` -> all A-D PASS (`chrom/verify2/REPORT.md`);
(c) completeness by adjacency closure (orchestrator, different method from Normaliz's double description), negative-tested (2% of vertices removed -> detected).
A third completeness check (PPL global double description, `chrom/verify/ppl_covrad.py`) was still running at the time of writing.
Data: `chrom/lattice_28812.json`, `chrom/W_isometry.json`, `chrom/covrad/outL9/`.
Not done: a human-written paper proof; formalisation; check against literature after 2026-09-16 beyond the authors' repository (arXiv blocked here).

# chi(R^10) <= 21609 — proved (computer-assisted), verified 2026-12-08 00:20 PT

Supersedes 28812 above. Previous proven bound 45619 (Ivanov-Glushkova 2026); their repository lists 21609 only as a candidate "without a trusted certificate" (floating-point strip certificate, margin 5e-4, "awaiting rationalisation").
Gain: 45619 -> 21609 = -24010 (-52.6%); share of the gap to the lower bound 729: 53.5%. (vs our 28812 of 12-07: a further -7203.)
Construction (theirs, rationalised by us): L10 = E8 (min norm 3) laminated by the Eisenstein layer a Z[w], a = 23/20, offset rounded to multiples of 1/24 in the E8 basis
(`chrom/lattice_21609.json`, built by `chrom/build.py 21609 24`); G10 = (3+w)E8 + Z[w]*3*(c,a), index 2401*9 = 21609.
Proof (direct route of FORMATS.md, no strip lemma):
1. Colouring lemma (chrom/SPEC.md): diam(Vor(L10)) < min over nonzero v in G10 of dist(V, V+v) => chi(R^10) <= 21609.
2. R(L10)^2 = 157285879/91411200 (~1.720641) exactly: P = {2x.h <= h.h} over 1614 lattice vectors (all Voronoi-relevant; P contains Vor(L10) in any case).
   Its 12,210,822 vertices were enumerated exactly by breadth-first search on the vertex graph (`chrom/verify/bfs_vertices.py`; on the 9-dim L9 it reproduces
   Normaliz's 1,031,456 vertices and R^2 exactly). Checked independently by code written from the spec by a separate agent and rerun by the orchestrator:
   every vertex lies in P with tight rank 10, exact max c^T G c = R2 (102 vertices attain it) (`chrom/verify2/verify_direct.py`, log covrad/outL10_21609/verify_direct.log);
   completeness: for every vertex and every edge direction (137,494,668 directed edges) the other endpoint is in the list (`chrom/verify2/complete_check2.py`,
   results covrad/outL10_21609/complete2_w0..3.json; hash membership, 128-bit). The vertex graph of a polytope is connected, so the list is complete.
   Hence diam^2 = 4 R^2 = 157285879/22852800 ~ 6.882565.
3. Separation: all 189 (up to sign) nonzero v in G10 with |v|^2 < 28 have exact dual certificates with D(v)^2 >= 7 > Lw = 139/20 = 6.95 > U = 69/10 >= diam^2;
   28 >= (sqrt Lw + sqrt U)^2 ~ 27.70 covers the rest (`chrom/dcert/dcert_21609.json`; verify_direct D0-D2 PASS).
Vertex file (1.0 GB, not in git): chrom/covrad/outL10_21609/bfs/vertices.txt, sha256 9b2f1816cad827d6346b3b9de69136cd845b72f72eaf7e3ceb836dd39a07c2bd; reproduce with
`python3 chrom/verify/bfs_vertices.py chrom/covrad/outL10_21609/L10_21609.facets.json OUT 4` (47 min on 4 cores).
Normaliz could not do this cell on this machine (OOM at 14 GB after 14.5 CPU-hours).
Not done: a written paper proof; formalisation; independent re-derivation of the BFS by a different global method (the independent check is the adjacency closure plus membership/rank).

# chi(R^11) <= 115248 — proved (computer-assisted), verified 2026-12-08 22:20 PT (run geo2)

Previous: 137781 (Pullagurla / Decomposition.ai, Zenodo 10.5281/zenodo.24533701, 2026-11-25, unrefereed; before that 3^11 = 177147).
Gain: 137781 -> 115248 = -22533 (-16.4%). Lower bound (for scale): chi(R^11) >= 1384 (as in our TARGETS.md).
Construction (theirs as a float candidate: github ivaleo/Chromatic, audit-data/pseudolattice_20260807/REPORT_msv.md, "laminating the 28812 base", m = 4,
width 1.000642 with a strip-certified base diameter): L11 = L10 x {0} + Z (c, t) with L10 = `chrom/lattice_28812.json`, t^2 = 19/40, c re-optimised by us
(`chrom/d11/opt11b.py`, seeded from their offset) and rounded to 1/480 in L10 coordinates; G11 = G10 x {0} + Z 4 (c, t); index 4 * 28812 = 115248.
Data: `chrom/d11/lattice_115248.json` (exact 11 x 11 Gram, sub), `chrom/d11/dcert_115248.json`, `chrom/d11/claim_115248.json`; spec `chrom/d11/SPEC11.md`.
Proof:
1. Colouring lemma (chrom/SPEC.md; dimension-free).
2. 1-dim lamination lemma (SPEC11.md, proved there): R(L11)^2 <= R(L10)^2 + t^2/4.
3. Exact R(L10)^2 = 24660631/15595200 ~ 1.581296: exact BFS on the vertex graph of P = {2x.h <= h.h} over all 1626 Voronoi-relevant vectors
   (`chrom/verify/bfs_vertices.py`, 11,416,296 vertices, 3815 s on 4 cores); independent checks (code written from the spec by a separate agent in run sloanes):
   `chrom/verify2/verify_direct.py` ALL PASS (every vertex in P exactly, tight rank 10 everywhere, exact max = R2, attained at 306 vertices),
   `chrom/verify2/complete_check2.py` (3 workers): every edge from every vertex, 124,752,168 directed edges, 0 endpoints missing (results
   `chrom/covrad/outL10_28812/complete2_w*.json`). Vertex file (948 MB, not in git) sha256 92620e1a4febc227ba52ea75e1159bb8f395a0ce584e4821341a08a80bb5500c;
   reproduce: `python3 chrom/covrad/facets_only.py chrom/lattice_28812.json chrom/covrad/outL10_28812 L10_28812` then
   `python3 chrom/verify/bfs_vertices.py chrom/covrad/outL10_28812/L10_28812.facets.json chrom/covrad/outL10_28812/bfs 4`.
   Hence diam(Vor L11)^2 <= U11 = 4 R(L10)^2 + 19/40 = 26512561/3898800 ~ 6.800185.
4. Separation: all 253 (up to sign) nonzero v in G11 with |v|^2 < 28 have exact dual certificates with D(v)^2 >= 7 (`chrom/dcert/make_dcert_rel.py`);
   Lw = 139/20 = 6.95 > U = 69/10 >= U11; 28 >= (sqrt Lw + sqrt U)^2 ~ 27.70 covers the rest.
Independent verifier of the 11-dim claim (Opus agent, from SPEC11/FORMATS/SPEC only): `chrom/verify3/verify_claim11.py chrom/d11/claim_115248.json` -> OVERALL PASS,
own exact enumeration of the 253 pairs, 26/26 negative tests on the real files behave as expected (`chrom/verify3/REPORT.md`).
As a by-product this also proves chi(R^11, [1, d]) <= 115248 for the forbidden interval width d = sqrt(7/6.800185) ~ 1.0146 (not a focus here).
Not done: a written paper proof; formalisation.
