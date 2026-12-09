# lrs global enumeration of P (1614 inequalities, L10_21609), review2 lead
- `python3 lrs/mk_ine.py prestige-geo/chrom/covrad/outL10_21609/L10_21609.covrad.json review2/lrs/L10P.ine` (integer rows b + a.x >= 0, scaled by 1600; facet list = L10_21609.facets.json)
- `nohup bash -c 'ulimit -v 8000000; time timeout 52000 nice -n 5 lrs lrs/L10P.ine big/L10P.ext' > lrs/lrs_run.log 2>&1 &` (lrslib 7.1, switched itself to GMP arithmetic; 1 core, no symmetry)
- Finished 03:00 PT: `*Totals: vertices=12210822 rays=0 bases=22629480`, 384 min user CPU, 48 MB RAM.
- `python3 lrs/lrs2canon.py big/L10P.ext | LC_ALL=C sort -u -S 3G > big/lrs.s`: 12,210,822 lines, sha256 711ca235e65d67dea3bd505ae6fb1553235b3fce2d2e9cefe477737658a063a9; `cmp big/lrs.s big/del_L10/vor.s`: identical (= Delaunay set = producer BFS set).
