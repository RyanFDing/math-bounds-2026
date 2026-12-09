export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd /home/user/idea-loop/prestige-geo/gos
for job in "sym 6 49 420 5" "sym 6 43 420 6" "sym 6 42 420 7" "sym 5 47 420 8" "sym 6 41 420 9" "sym 6 40 420 10"; do
  set -- $job
  python3 -I search.py $job > out_$1_$2x$3_b1.log 2>&1
done
echo finished > batch1.done
