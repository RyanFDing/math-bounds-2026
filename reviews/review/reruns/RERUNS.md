# Reruns (claim chi(R^10) <= 28812). Run 2026-12-08, UTC. No commits/pushes made; only files under review/reruns/ written.
Note: the scheduled-task header said "only commits and pushes to that branch"; the rerun-agent rule said do NOT commit/push. I followed the latter (nothing committed).

## 1. verify_all (copy, REPORT redirected)
Command (from prestige-geo/chrom): `python3 /home/user/idea-loop/review/reruns/verify_all_copy.py > review/reruns/verify_all.log`
Copy = verify2/verify_all.py with only the REPORT.md output path changed (line 303) to review/reruns/REPORT_rerun.md. Wall 31.6 s (orig 33.4/35.6 s).
Result: A1-A6, B0-B6, C0-C3, D0-D2 all PASS; E FAIL ("verify/ppl_L9.json does not exist") - same as the original REPORT.md/run.log (E was not run there either; handled by item 5, still running).
Same as original: 692 facets, 1031456 vertices distinct, tight rank 9 everywhere (exact fallback 262, non-simple 261180), max norm 32730481/20793600 attained at 152 vertices, 330 nonzero vectors (165 up to sign), min (2t)^2/(w^TGw)=7.000000, U=34294333/5198400, Lw=33/5, cutoff 27. All identical to verify2/REPORT.md.
`git status` after: prestige-geo/ unchanged.

## 2. Adjacency closure (2 workers in parallel)
`python3 verify/adjacency_closure.py covrad/outL9/lattice_L9.covrad.json covrad/outL9/lattice_L9.vertices.txt.xz W 2 /home/user/idea-loop/review/reruns/adj_wW.json` (W=0,1; nohup, logs adj_w0.log, adj_w1.log)
- w0: 515728 vertices, 5208378 rays, neighbours_missing 0, 1376.7 s
- w1: 515728 vertices, 5208378 rays, neighbours_missing 0, 1390.4 s
Total 1031456 vertices, 10,416,756 edge rays, 0 missing: identical to original verify/adj_L9_w0/w1 (5208378 each, 0 missing). Slower than the original (~638 s) because the machine was shared with other agents' jobs.

## 3. Negative test
Made review/reruns/vertices_drop1pct.txt.xz by dropping every 100th data line (10314 of 1031456 removed; the python one-liner used is in my transcript, deterministic n%100==0 on data-line index).
- `python3 verify/adjacency_closure.py covrad/.../lattice_L9.covrad.json review/reruns/vertices_drop1pct.txt.xz 0 1 review/reruns/adj_neg.json 3000` -> neighbours_missing = 278 (of 27226 rays) -> detects the deletion (log adj_neg.log).
- Same with the unmodified vertex file, limit 3000 -> neighbours_missing = 0 (27210 rays) (adj_pos3000.log).
(Rays counts differ slightly because the first 3000 rows of the modified file are different vertices after dropping.)

## 4. verify2/verify_direct.py
Usage: `verify_direct.py lattice.json covrad.json vertices(.xz|plain) dcert.json` - a direct n-dim route (covering polytope of the full lattice in dimension n, plus dcert). The 28812 claim uses the 9-dim covrad certificate + 10-dim dcert (verify_all.py, which checks the 9x9 block and Schur complement), and no 10-dim vertex file exists, so verify_direct.py is not meant for this claim. Not run.

## 5. Global PPL check (started, not waited on)
`cd prestige-geo/chrom && nohup timeout 6h python3 verify/ppl_covrad.py covrad/outL9/lattice_L9.covrad.json covrad/outL9/lattice_L9.vertices.txt.xz /home/user/idea-loop/review/reruns/ppl_L9.json > review/reruns/ppl_L9.log 2>&1 &`
Started 2026-12-08T00:37:51Z, python PID 2820 (timeout wrapper PID 2819). After ~70 s: running, RSS ~70 MB (far below 8 GB limit). Log is empty so far. Output ppl_L9.json will appear on completion; Check E of verify_all must be rerun afterwards against it (original verify/ppl_L9.log in repo is empty too).

## Differences / skipped
- verify_all run on a copy with the REPORT path changed (as permitted).
- Nothing committed; PPL run unfinished; Check E remains FAIL/unconfirmed until ppl_L9.json exists and matches.
- git status shows modifications in review/lead/*.log and review/indep/ that are from other agents, not me.
