# Item 3 (other dimensions): budget arithmetic for the product route (run geo2, 2026-12-08 20:45 PT)

Product calculus (Ivanov-Glushkova): for an orthogonal sum of coloured cells, the colouring is valid iff
sum_i diam_i^2 / D_i^2 < 1 (after free rescaling of the blocks); colours multiply.
Cells used (cost = diam^2/D^2): E8/2401 6/7; E6*/343 6/7; 7203 (n=9) 1/1.0166127^2; 1029 (n=7) 1/1.032878^2;
21609 (n=10, ours, exact) 6.882565/7; 28812 (n=10, measured diam^2 6.3252) 6.3252/7; 132, 43, 15 (n=5,4,3);
A2/7 4/7; A2/19 4/31; Z/k 1/(k-1)^2. Exhaustive search over multisets (script inline in the geo2 transcript):

| n | target (Pullagurla 2026) | best product | cells |
|---|---|---|---|
| 11 | 137781 | 144060 | 28812 + Z/5 |
| 12 | 400221 | 1008420 | 28812 + Z/5 + Z/7 |
| 13 | 1240029 | 8470728 | 28812 + Z/6 + Z/7 + Z/7 |
| 14 | 4251528 | 90354432 | 28812 + Z/7 + Z/7 + Z/8 + Z/8 |

So products of known cells do not reach the Decomposition.ai bounds for n >= 11; the lamination (layer over a base whose
width exceeds 1) is needed. For n = 11 that is the 115248 candidate (28812 base + 1-dim layer, m = 4), being proved.
For n = 12 the lamination candidates in this family (28812 cell + Eisenstein layer of norm N <= 13: 259308 .. 374556;
E8 + Z[w]-rank-2 layer, 2401 N^2: N = 9 -> 194481) would need an exact covering radius of a 12-dimensional cell
(the 10-dimensional 21609 cell already has 12.2M Voronoi vertices); not attempted in this run.
Ivanov-Glushkova's own screens (REPORT_msv.md): n = 12 window m*7^6 exhaustively negative; 28812 + A2/N needs d2^2 >= 12.33
(max 12 at N = 25); laminating 144060 needs m >= 8.
