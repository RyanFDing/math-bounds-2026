#!/bin/sh
# runs after Normaliz writes L10_21609.out: certificate, completeness (3 workers), independent checks (1 worker)
cd /home/user/idea-loop/prestige-geo/chrom
O=covrad/outL10_21609
until grep -q "written" $O/nmz.log; do sleep 20; pgrep -f nmz_file.py >/dev/null || grep -q written $O/nmz.log || { echo "nmz died" > $O/PIPE_FAIL; exit 1; }; done
echo "out2cert start $(date)" >> $O/pipeline.log
python3 covrad/out2cert.py $O/L10_21609.out $O/L10_21609.facets.json $O/L10_21609 >> $O/pipeline.log 2>&1 || { echo fail > $O/PIPE_FAIL; exit 1; }
echo "checks start $(date)" >> $O/pipeline.log
for w in 0 1 2; do python3 verify/adjacency_closure2.py $O/L10_21609.covrad.json $O/L10_21609.vertices.txt $w 3 $O/adj_w$w.json > $O/adj_w$w.log 2>&1 & done
OMP_NUM_THREADS=1 python3 -I verify2/verify_direct.py lattice_21609.json $O/L10_21609.covrad.json $O/L10_21609.vertices.txt dcert/dcert_21609.json > $O/verify_direct.log 2>&1
wait
echo "all done $(date)" >> $O/pipeline.log
