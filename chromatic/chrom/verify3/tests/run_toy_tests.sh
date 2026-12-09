#!/bin/sh
# Regenerate the toy instances and run positive / negative tests (one process at a time, one thread).
export OMP_NUM_THREADS=1
cd "$(dirname "$0")"
python3 make_toy.py 2 3 - 13 60                  # toy/         : true claim, loose Lw        -> PASS expected
python3 make_toy.py 2 3 21/2 13 80 toy_tight     # toy_tight/   : true claim, Lw near min D^2 -> PASS expected
python3 make_toy.py 1 2 4 7 30 toy_false         # toy_false/   : false claim (min D^2 < Lw)  -> FAIL expected
python3 make_toy.py 2 3 - 7 60 toy7              # toy7/        : Lw = U (boundary)           -> FAIL expected
for c in toy_claim.json toy_tight/toy_claim.json toy_false/toy_claim.json toy7/toy_claim.json; do
  python3 ../verify_claim11.py $c --n 3 > /dev/null; echo "$c: exit $?"
done
python3 float_count.py toy_tight/toy_lattice.json toy_tight/toy_dcert.json
python3 negtests.py toy_claim.json --n 3
python3 negtests.py toy_tight/toy_claim.json --n 3
