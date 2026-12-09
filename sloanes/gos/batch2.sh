export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd /home/user/idea-loop/prestige-geo/gos
for job in "sym 6 41 600 11" "hop 6 48 480 12" "hop 6 41 480 13" "sym 6 42 420 14" "sym 6 40 420 15"; do
  set -- $job
  python3 -I search.py $job > out_$1_$2x$3_b2.log 2>&1
done
echo finished > batch2.done
