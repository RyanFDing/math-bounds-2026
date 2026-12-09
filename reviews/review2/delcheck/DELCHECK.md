# DELCHECK: adversarial review of review2/delaunay/deltile.py (+ gen_vertices.py, canon.py)

Run review2, subagent "delcheck", 2026-12-08 22:30 to 22:55 PT. One core (taskset -c 3). Nothing committed or pushed.

## Verdict

**I found no bug that affects the result. The L10 output is a valid completeness certificate, but only once the full recheck below is included.**

- deltile.py on its own is sound in its mathematics. As written it is not fully proof-grade, for two reasons:
  - It picks the flip candidates with a floating-point screen.
  - It never checks exactly that each cell's sphere is empty. Its "volume identity" then depends on every listed cell being a genuine Delaunay cell. A bogus cell would overlap others, and its volume could make up for a missing class.
- I closed both gaps without using the program's code. My own code uses only exact Python integers and Fractions: no flint, PPL or numpy where a result is decided. It checks **all 176,746 orbit representatives** in classes.pkl, not only a sample:
  - Every sphere is empty, and the lattice points on it are exactly the stored points: 0 violations.
  - My own placing (beneath-beyond) triangulation gives the same volume as deltile for every cell: 176,746 of 176,746 agree.
  - Orbit sizes and canonical keys are recomputed, and the group is checked (order 6, integer isometries with det ±1, equal to <W, -I>).
  - Σ orbit size × (10!·vol) = 3,628,800 = 10! exactly, using my own volumes.
- These premises together prove the result. The genuine Delaunay cells are pairwise distinct mod L, there are 1,060,476 of them, and their volumes add up to the covolume. So they are the whole Delaunay tiling mod L.
- It follows that Vor(0) has exactly 12,210,822 vertices, the set {c − s}. The covering radius squared is max r² = 157285879/91411200 ≈ 1.720641, reached by 102 vertices (1 orbit representative).

## Issues, ranked by severity (none changes the result)

1. **Medium (rigour; now closed by delcheck).** deltile.py:116-131, the float screen in `flip()`.
   - Only the candidates that pass a float screen (`t <= tmin + 1e-7(1+|tmin|)`, line 122) are recomputed exactly.
   - If the screen missed a true minimiser, the new "cell" would have a sphere that is not empty. Nothing in deltile detects that.
   - The assert at line 131 (`best >= tmin - 1e-6`) is vacuous for this failure mode. A missed minimiser makes `best` too large, not too small.
   - In practice the float error is about 1e-14, far below the 1e-7 margin. The inputs are bounded: |v|² ≤ 7.2, |c − f0| = r ≤ 1.32 and B is an exact integer. Still, the code does not prove this.
   - Effect on the certificate: docstring line 16 ("a missing class would make the sum fall short") needs every listed cell to be genuine. A bogus overlapping cell could compensate for a missing class.
   - Closed: the exact emptiness check of all 176,746 representatives found 0 points strictly inside a sphere and 0 mismatches of the points on it.
2. **Low (rigour; closed).** deltile.py:64-96, `short_vectors`.
   - It uses float Cholesky with a relative slack of 1e-9 (line 74) and ±1e-9 in the ceil/floor (line 80). Each vector is then filtered exactly (line 95), so the list contains only correct vectors, but its completeness is not proved.
   - My exact enumeration (own LDLᵀ, no floats) gives exactly 8,634 nonzero vectors with |v|² ≤ 36/5. Since the program's list is an exact-filtered subset of that set, equal counts mean the two sets are identical.
   - The run only needs vectors with |v|² ≤ 4·max r² ≈ 6.883 < 7.2 (7,362 such vectors).
3. **Low (documentation and over-claim).** Docstring lines 13-16.
   - Certificate "(i) closure" is just the BFS terminating, using the same `flip()`. It is not independent of how correct `flip()` is.
   - The flip results are not stored, so closure cannot be rechecked from the output files.
   - Certificate (ii) is valid only together with genuineness (see item 1). The docstring does not say so.
4. **Low (reproducibility).**
   - deltile.py:18: the usage line leaves out the 5th argument (the symmetry file).
   - deltile.py:228: `Nmax` defaults to None, which would crash in `short_vectors`.
   - The exact command line of the L10 run is not recorded anywhere in the repo: there is no deltile entry in review2/big/commands.txt or the notes. The log confirms that Nmax = 36/5 and group order 6 were used.
   - The run used the current file. Its mtime is 04:29:05Z and the run started at about 04:30:27Z (06:17:27Z minus 6420 s).
5. **Info.** deltile.py:116: `B = Va @ m` uses numpy int64, which would overflow without warning.
   - A bound shows this cannot happen here. Coordinate differences inside any cell are at most 4, so facet-normal entries are at most 25⁹ ≈ 3.8e12 (Hadamard bound; a primitive normal divides the cofactor vector). Short-vector coordinates are at most 4. So |B| ≤ 1.5e15, far below 9.2e18.
6. **Info (common mode).** deltile uses PPL for facets (line 166) and for the faces in the pulling triangulation (line 183). The report notes that the producer also uses PPL. My volume recheck uses no PPL and agrees on every cell, so PPL no longer matters for soundness: facets only steer the search.

## What I checked in the reasoning (questions 1-3)

**Q1: Is every cell produced a genuine Delaunay cell?**
- The flip formula is correct. With A(y) = |c − y|² − |c − f0|² and B(y) = m·(y − f0), moving the centre to c + tG⁻¹m leaves the points of F equidistant. The excess for y is A(y) − 2tB(y).
  - Points with B < 0 stay strictly outside (A ≥ 0, t > 0).
  - Points with B = 0 and A = 0 are exactly F. In the PPL case Fp is all points on the hyperplane (line 169).
  - Points with B > 0 enter at A/(2B).
- The short-vector argument is correct, including when the list's minimum t is larger than the true minimum t*:
  - The true minimiser y* then lies strictly inside the sphere for the list's choice of t, with centre c1 and radius r1.
  - Both y* and f0 are within reach of that sphere, so |y* − f0| < 2r1.
  - So 4r1² ≤ Nmax (checked at line 136) forces y* into the list, a contradiction.
- Ties are handled correctly: every exact minimiser is added.
- The start cell (lines 263-281) is correct:
  - The initial sphere is empty apart from 0 (asserted).
  - Each growth step moves along G⁻¹m with m ⟂ aff(T), so the new points satisfy B > 0, lie outside aff(T), and the rank strictly increases.
  - Once the rank is n, T is the full set of points on the sphere.

**Q2: Is the volume identity a valid certificate as implemented?**
- The key is min over g of frac(g·c) (lines 218-261).
  - A cell is determined by its centre, so distinct keys mean distinct orbits.
  - The orbit size is the number of distinct frac keys, which is the number of distinct cells mod L in the orbit.
  - Double counting is therefore impossible.
- Each element g is unimodular, so it preserves volume.
- The pulling triangulation is correct:
  - `face_split` skips equalities and treats each irredundant inequality of the lower-dimensional polytope as one of its facets.
  - The apex differs from one recursion level to the next, but volume only needs some subdivision of each facet, so this does not matter.
- The only way to compensate is a non-genuine cell, which is excluded by the full check.

**Q3: Are the Vor(0) vertices {c − s}, and is max r² the covering radius squared?**
- Correct. A Voronoi vertex of 0 is a point whose nearest-point set contains 0 and is full-dimensional. That is exactly the centre of a Delaunay cell translated so that one of its points s sits at 0.
- Different (class, s) pairs give different vertices, because the centre determines the cell. So the count is Σ orbit size·|D| = 12,210,822.
  - Consistent with this, `sort -u` removed nothing: vor.txt and vor.s are both 935,795,754 bytes.
- |c − s|² = r², and the maximum of a convex function over a polytope is reached at a vertex, so max r² is the covering radius squared.
- gen_vertices.py and canon.py are correct: one g per distinct key, and the orbit-size assert is satisfied.

## Checks done (own code: review2/delcheck/dc_common.py)

| Check | Scope | Result |
|---|---|---|
| Self-tests (selftest.py): Bareiss det vs. permutation expansion (200); placing volume on cube3, cube4, cross4, an octagon and 200 random convex polygons (vs. shoelace); exact ball enumeration vs. brute force on 4-dim forms | — | all pass |
| Group: integer entries, det ±1, gᵀGg = G, closed under products, contains ±I, equals <W, -I> | all 6 elements | pass, order 6 |
| Key = min over the orbit of frac(g c); orbit size = number of distinct keys | all 176,746 | pass |
| All stored points exactly at distance r² from c (integer arithmetic); pts sorted and distinct; affine rank n | all | pass |
| Simplex volumes by Bareiss det | all 109,025 simplex orbits | equal to stored |
| Counts: Σ osz = 1,060,476; Σ osz·\|D\| = 12,210,822; cells_by_size | all | equal to summary_L10.json |
| max r² = 157285879/91411200; 102 vertices; 1 representative; 4·max r² ≤ 36/5 | all | pass |
| Exact short-vector count for \|v\|² ≤ 36/5 (no floats) | — | 8,634 (equal to the run) |
| **Exact emptiness**: own exact Fincke-Pohst (rational LDLᵀ, exact interval expansion, no floats); no lattice point strictly inside; points on the sphere equal the stored points | 2,000 random (seed 20261209) + all 218 cells with ≥ 16 points (2,215 in total), **then all 176,746** | 0 violations |
| **Exact volume by placing triangulation** (random insertion order, own Bareiss) | sample, **then all 176,746** | 176,746 of 176,746 equal stored; up to 256 simplices per cell |
| Volume identity from own volumes and own orbit sizes | all | Σ = 3,628,800 = 10! |
| Negative controls (neg_controls.py) | 20 cells each | enlarged radius 1.5r² finds 10-30 extra points; centre perturbed by 1/1000 towards a vertex flagged 20 of 20; dropping a vertex shrinks the volume 2 of 2; smallest orbit contribution 6 > 0 |

Outputs:
- review2/delcheck/cheap_all.json and cheap_all.log
- review2/delcheck/sample_check.jsonl and sample_check.log
- review2/delcheck/full_check.log and full_summary.log
- review2/delcheck/neg_controls.log and selftest.log
- review2/big/delcheck/full_check.jsonl (one row per orbit; git-ignored)

## Commands run (verbatim, in order; all from /home/user/idea-loop unless a cd is shown)

```
cd /home/user/idea-loop && git branch --show-current && ls review2/ review2/delaunay/ review2/big/ review2/big/del_L10/ && wc -l review2/delaunay/*.py && cat review2/delaunay/summary_L10.json | head -60; date; TZ=America/Los_Angeles date
cd /home/user/idea-loop && cat -n review2/delaunay/deltile.py review2/delaunay/canon.py review2/delaunay/gen_vertices.py
cd /home/user/idea-loop && head -c 1500 prestige-geo/chrom/lattice_21609.json; echo; cat review2/delaunay/W_21609.json; echo; cat review2/delaunay/compare_L10.txt | head -40; tail -5 review2/delaunay/log_L10.txt; cat review2/big/del_L10/summary.json | head -5; ls -la review2/big/del_L10/; grep -n -i "delaunay\|deltile" review2/REPORT.md | head -30; cat .gitignore | head; ls review2/delcheck 2>&1
cd /home/user/idea-loop && git check-ignore -v review2/big/x; python3 -c "import PyNormaliz" 2>&1; python3 -c "import scipy; print(scipy.__version__)"; python3 --version; nproc; uptime; cat review2/big/del_L10/log.txt | head -30; git log --oneline -3; git status --short | head
cd /home/user/idea-loop && git log --format='%h %ci %s' -- review2/delaunay/deltile.py; stat -c '%y %n' review2/delaunay/deltile.py review2/big/del_L10/classes.pkl review2/big/del_L10/log.txt; head -c 300 review2/big/del_L10.out; grep -n "deltile" review2/big/commands.txt | head
free -g; ps aux --sort=-%cpu | head -8 | cut -c1-200
mkdir -p /home/user/idea-loop/review2/delcheck /home/user/idea-loop/review2/big/delcheck && cat > /home/user/idea-loop/review2/delcheck/dc_common.py <<'EOF' ... EOF; echo ok
cd /home/user/idea-loop/review2/delcheck && cat > selftest.py <<'EOF' ... EOF; taskset -c 3 python3 selftest.py      # (tool timeout; brute-force box too slow)
pkill -f "python3 selftest.py"; cd /home/user/idea-loop/review2/delcheck && sed -i 's/for trial in range(30):/for trial in range(12):/; s/range(-15, 16), repeat=4/range(-9, 10), repeat=4/; s/abs(x) < 14/abs(x) < 8/; s/rnd.randint(1, 40), 7)/rnd.randint(1, 20), 7)/' selftest.py && grep -n "B = \[\[" selftest.py
cd /home/user/idea-loop/review2/delcheck && timeout 900 taskset -c 3 python3 selftest.py 2>&1 | tee /home/user/idea-loop/review2/delcheck/selftest.log      # failed: brute box too small (test bug)
cd /home/user/idea-loop/review2/delcheck && cat > cheap_all.py <<'EOF' ... EOF; cat > sample_check.py <<'EOF' ... EOF; cat <selftest output>
cd /home/user/idea-loop/review2/delcheck && cat > <scratchpad>/dbg.py <<'EOF' ... EOF; timeout 600 taskset -c 3 python3 <scratchpad>/dbg.py
cd /home/user/idea-loop/review2/delcheck && python3 - <<'EOF' (patch selftest.py: brute box from float G^-1 diagonal, 25 trials) EOF; timeout 1200 taskset -c 3 python3 selftest.py 2>&1 | tee selftest.log
cd /home/user/idea-loop && nohup taskset -c 3 python3 review2/delcheck/cheap_all.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json review2/delaunay/W_21609.json > review2/delcheck/cheap_all.log 2>&1 &
until grep -q seconds /home/user/idea-loop/review2/delcheck/cheap_all.log || ! pgrep -f cheap_all.py >/dev/null; do sleep 5; done; tail -40 /home/user/idea-loop/review2/delcheck/cheap_all.log
cd /home/user/idea-loop && nohup taskset -c 3 python3 review2/delcheck/sample_check.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json review2/delcheck/sample_check.jsonl sample 2000 20261209 > review2/delcheck/sample_check.log 2>&1 &
cd /home/user/idea-loop/review2/delcheck && python3 -c "<summarise sample_check.jsonl>"; sed -i 's/  MODE all START STEP   : every STEP-th orbit rep starting at START (in pickle order), emptiness only unless len>=12/  MODE all START STEP   : every STEP-th orbit rep starting at START (in pickle order); emptiness and placing volume/; s/    dovol = lambda pts: False/    dovol = lambda pts: True/' sample_check.py && grep -n "dovol\|MODE all" sample_check.py
cd /home/user/idea-loop && nohup taskset -c 3 python3 review2/delcheck/sample_check.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json review2/big/delcheck/full_check.jsonl all 0 1 > review2/delcheck/full_check.log 2>&1 &
cd /home/user/idea-loop && grep -rn "deltile" review2/big/commands.txt review2/*.md review2/delaunay/*.txt 2>/dev/null | head; ls review2/big/del_L9 review2/big/del_E8; head -3 review2/delaunay/compare_L9.txt
cd /home/user/idea-loop && grep -n "del_\|W_21609\|gen_vertices\|canon.py" review2/big/commands.txt | head; grep -rn "W_21609\|del_L10" review2 --include=*.md --include=*.txt --include=*.sh 2>/dev/null | grep -v "^review2/big/del_L10/vor\|prod.s" | head
cd /home/user/idea-loop/review2/delcheck && cat > neg_controls.py <<'EOF' ... EOF; tail -2 full_check.log
until grep -q '"checked"' /home/user/idea-loop/review2/delcheck/full_check.log || ! pgrep -f "sample_check.py" >/dev/null; do sleep 10; done; tail -3 /home/user/idea-loop/review2/delcheck/full_check.log
cd /home/user/idea-loop && taskset -c 3 python3 - <<'EOF' (sum own volumes x orbit sizes from full_check.jsonl) EOF 2>&1 | tee review2/delcheck/full_summary.log; taskset -c 3 python3 review2/delcheck/neg_controls.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json 2>&1 | tee review2/delcheck/neg_controls.log      # neg_controls crashed (dropped vertex -> not full-dim)
cd /home/user/idea-loop && python3 - <<'EOF' (patch neg_controls.py: skip non-full-dim drops) EOF; taskset -c 3 python3 review2/delcheck/neg_controls.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json 2>&1 | tee review2/delcheck/neg_controls.log
cd /home/user/idea-loop && sed -i 's|r2 \* Fr(11, 10))) - len(pts))|r2 * Fr(3, 2))) - len(pts))|; s|res\["extra_points_at_1.1r2_min"\] = min(ext)|res["extra_points_at_1.5r2_min_max"] = [min(ext), max(ext)]|' review2/delcheck/neg_controls.py && taskset -c 3 python3 review2/delcheck/neg_controls.py review2/big/del_L10/classes.pkl prestige-geo/chrom/lattice_21609.json 2>&1 | tee review2/delcheck/neg_controls.log | head -4
cd /home/user/idea-loop && ls -la review2/delcheck review2/big/delcheck && cat review2/delcheck/neg_controls.log && git status --short review2/delcheck && TZ=America/Los_Angeles date
cd /home/user/idea-loop && git log --oneline -3 -- review2/delcheck; git check-ignore -v review2/delcheck/__pycache__/x.pyc; rm -rf review2/delcheck/__pycache__
```

Heredoc bodies are elided ("..."); the resulting files are in review2/delcheck/. `<scratchpad>` is this session's scratchpad directory.

## Deviations and notes

- **Volume method.** PyNormaliz is not installed. I did not install anything, so I used my own exact placing triangulation, which the task allows as an alternative.
- **Scope.** I went beyond the requested sample (2,000 random plus all cells with ≥ 16 points). After the sample passed, I ran the emptiness and volume checks on all 176,746 representatives, because that took only 11 minutes on one core.
- **Extra file outside review2/delcheck.** I wrote one throwaway debugging script (dbg.py) to the session scratchpad directory. It was used to find a bug in my own self-test's brute-force box.
- **Failed attempts of my own.** These were fixed and rerun:
  - First self-test: too slow, killed with pkill (my own process only).
  - Second self-test: brute-force box too small.
  - First negative-control runs: a vertex drop made a cell lower-dimensional, and a 1.1r² radius was too small a control.
- **Cleanup.** I removed my review2/delcheck/\_\_pycache\_\_.
- **Files committed by others.** Some delcheck files were already committed by the lead while I was working (commits dc22a7d, 2621d53). I did not commit.
- **Not rechecked.** I did not regenerate the 12.2M-vertex file or recompare it with the producer's file. I only checked the count, max r² and the absence of duplicates (via file sizes) against the pickle.
