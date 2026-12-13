#!/bin/bash
# run all four checkers on every file in vdw16/found; prints one line per file
V=/home/user/math-bounds-2026/vdw/verify
for f in $(ls found/W_*.txt | sort -V); do
  a=$(python3 -I code/bfcheck.py $f | awk '{print $1}')
  b=$(python3 -I $V/vdw_verify.py $f | tail -1 | awk '{print $1}')
  c=$(python3 -I $V/vdw_verify_indep.py $f | tail -1 | awk '{print $1}')
  d=$(python3 -I $V/vdw_check.py $f | tail -1 | grep -oE "A=[A-Z]+|B=[A-Z]+" | tr "\n" " ")
  echo "$f bfcheck=$a vdw_verify=${b%:} indep=$c vdw_check=[$d]"
done
