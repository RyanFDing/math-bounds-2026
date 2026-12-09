# review2 rerun: vertex enumeration of the L10_21609 covering-radius polytope

Machine: 4 cores; BFS used 2 workers, other jobs 1 core each. All commands run from /home/user/idea-loop/prestige-geo/chrom unless noted.

## Results
| check | expected | got | result |
|---|---|---|---|
| BFS finished (DONE line) | 12210822 vertices, R2=157285879/91411200 | `DONE 12210822 vertices; R2 = 157285879/91411200 1.720641223394945` | PASS |
| summary.json vs bfs_summary.json | n_vertices 12210822, R2_upper 157285879/91411200, 102 at max, 17 levels | identical on all fields (n, n_vertices, R2_upper, R2_float, 102, levels=17); only seconds differ (7281.1 vs 2811.3) | PASS |
| sha256 of vertices.txt | 9b2f1816cad827d6346b3b9de69136cd845b72f72eaf7e3ceb836dd39a07c2bd | 210d0897ab0c25a585bf51148520b218770d51373708dee5f8391a866f4dc585 | **MISMATCH** (see note) |
| duplicate lines | 0 | 0 (sort|uniq -d empty; canon file also has 0 dups) | PASS |
| closed under c -> -c | yes | yes (sorted canonical list == sorted negated list, cmp identical) | PASS |
| vertex lines already canonical (D>0, gcd=1) | - | yes: sorted raw lines (header removed) == canon_prod.txt | info |
| verify_direct.py | ALL PASS, max=157285879/91411200, 102 at max | ALL PASS (523.6s); B1..B5, D0-D2 all PASS, identical figures to producer log except timing and "exact fallback" count (4017 vs 3927, a float-vs-exact path count that depends on order) | PASS |
| complete_check2.py worker 0 of 16 (sample) | 0 missing | vertices_checked 763177, edges 8595113, endpoints_missing 0, infeasible 0, non_vertex 0, unbounded 0, ok true (pass1 21.8s, pass2 701.1s) | PASS |

SHA note: the file has the same 12210822 distinct vertices (set equality is implied by identical canon form, but only checked against the producer by count/R2/max/102, not by line-for-line diff since the producer's file is not available). The raw file's byte order depends on worker scheduling in the level-synchronous BFS, so a byte-identical sha is not expected from 2 workers vs 4. Order-independent hashes of mine: sha256 of `LC_ALL=C sort` of vertex lines (header excluded) = 711ca235e65d67dea3bd505ae6fb1553235b3fce2d2e9cefe477737658a063a9 (equals sha256 of canon_prod.txt); sha256 of sorted file including the header comment line = d27cc5c442ed302482dc6b6d683df3b9940d14178ad3b8c8d948c3044d7fc44e. The claimed sha was not matched by raw or sorted forms. The producer's sha therefore cannot be confirmed; the substantive checks (count, R2, 102 maximisers, verify_direct, completeness sample, negation closure) all agree.

## canon_prod.txt format
/home/user/idea-loop/review2/big/canon_prod.txt (git-ignored): 12210822 lines "D c1 c2 ... c10", single spaces, decimal integers, vertex = (c1..c10)/D, D>0, gcd(D,c1..c10)=1, no header, sorted by `LC_ALL=C sort` (bytewise). sha256 711ca235e65d67dea3bd505ae6fb1553235b3fce2d2e9cefe477737658a063a9. Coordinates are in the basis of the facets.json/gram (the producer's coordinates, same as the vertex file: "t c1..cn" meaning c/t).

## Timings
BFS 7281.1 s wall (2 workers, 17 levels; log review2/rerun/bfs.log, summary review2/big/bfs/summary.json). verify_direct 8m43.7s wall (1 core, log verify_direct.log, time in verify_direct.time). complete_check2 w0/16: ~12 min.

## Commands (verbatim)
```
git branch --show-current ; pgrep -af bfs_vertices          # no instance running
cd prestige-geo/chrom; nohup python3 verify/bfs_vertices.py covrad/outL10_21609/L10_21609.facets.json /home/user/idea-loop/review2/big/bfs 2 > /home/user/idea-loop/review2/rerun/bfs.log 2>&1 &
timeout 590 bash -c 'until grep -q DONE review2/rerun/bfs.log; do sleep 30; done'    # repeated ~12 times
sha256sum review2/big/bfs/vertices.txt
OMP_NUM_THREADS=1 python3 -I verify2/verify_direct.py lattice_21609.json covrad/outL10_21609/L10_21609.covrad.json /home/user/idea-loop/review2/big/bfs/vertices.txt dcert/dcert_21609.json > /home/user/idea-loop/review2/rerun/verify_direct.log 2>&1     # wrapped in bash `time`
python3 -I verify2/complete_check2.py covrad/outL10_21609/L10_21609.covrad.json /home/user/idea-loop/review2/big/bfs/vertices.txt --worker 0 --nworkers 16 --out /home/user/idea-loop/review2/rerun/complete2_w0of16.json > /home/user/idea-loop/review2/rerun/complete2_w0of16.log 2>&1
# from review2/, LC_ALL=C; canon.py = review2/rerun/canon.py (normalise D>0/gcd, mode "neg" negates c first)
tail -n +2 big/bfs/vertices.txt > big/raw_nohdr.txt
sort -S 2G -T big big/raw_nohdr.txt | uniq -d | wc -l
python3 -I rerun/canon.py canon < big/raw_nohdr.txt | sort -S 2G -T big > big/canon_prod.txt
uniq -d big/canon_prod.txt | wc -l ; sort -c -u big/canon_prod.txt
python3 -I rerun/canon.py neg < big/raw_nohdr.txt | sort -S 2G -T big > big/neg_sorted.txt
cmp big/canon_prod.txt big/neg_sorted.txt
sha256sum big/canon_prod.txt ; sort -S 2G -T big big/raw_nohdr.txt | sha256sum ; sort -S 2G -T big big/bfs/vertices.txt | sha256sum
cmp <(sort -S2G -T big big/raw_nohdr.txt) big/canon_prod.txt
```
(Also read-only greps/heads of scripts and logs; a `cmp` of the first 100000 canonicalised lines against raw produced a harmless BrokenPipe from `head`.)

## Deviations
- vertices.txt path passed as absolute path to verify_direct/complete_check2; covrad json's vertices_file field not used (the scripts take the path as argument). No other adaptation.
- complete_check2 run as worker 0 of 16 concurrently with verify_direct (2 cores total).
- sha256 mismatch as above; nothing skipped. Full complete_check2 not run, as instructed.
