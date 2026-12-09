# BFS rerun with W=4 (review2 lead), 2026-12-08 22:47-23:52 PT
Command (from prestige-geo/chrom, single instance checked with pgrep first):
`nohup python3 verify/bfs_vertices.py covrad/outL10_21609/L10_21609.facets.json /home/user/idea-loop/review2/big/bfs4 4 > /home/user/idea-loop/review2/rerun/bfs4.log 2>&1 &`
Result: `DONE 12210822 vertices; R2 = 157285879/91411200` (4053 s, other jobs sharing the cores).
sha256 big/bfs4/vertices.txt = 9b2f1816cad827d6346b3b9de69136cd845b72f72eaf7e3ceb836dd39a07c2bd = the sha256 claimed in prestige-geo/records/chrom/README.md (byte-identical reproduction; output order is deterministic for fixed W, the W=2 rerun differs only in line order).
Sorted canonical form (delaunay/canon.py | LC_ALL=C sort -u): sha256 711ca235e65d67dea3bd505ae6fb1553235b3fce2d2e9cefe477737658a063a9 = the Delaunay set (delaunay/compare_L10.txt).
