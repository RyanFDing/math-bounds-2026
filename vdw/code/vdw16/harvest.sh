#!/bin/bash
# copy new pool/cands bests into found/ (after bfcheck), make the r=24 product of the best r=16, run verify_found.sh
cd /home/user/idea-loop/vdw16
len(){ awk 'NR==1{print $1}' $1; }
for r in 14 15 16 17 23; do
  b=$(for f in pool/*.txt cands/*.txt; do [ -f $f ] && [ "$(awk 'NR==1{print $2}' $f)" = "$r" ] && echo "$(len $f) $f"; done | sort -n | tail -1 | cut -d' ' -f2)
  [ -z "$b" ] && continue; n=$(len $b)
  if [ ! -f found/W_${r}_3_n$n.txt ] && [ $n -gt $(ls found/W_${r}_3_n*.txt 2>/dev/null | sed 's/.*_n\([0-9]*\).txt/\1/' | sort -n | tail -1 || echo 0) ]; then
    if python3 -I code/bfcheck.py $b | grep -q '^VALID'; then cp $b found/W_${r}_3_n$n.txt; echo "harvested r=$r n=$n from $b"; fi
  fi
done
n16=$(ls found/W_16_3_n*.txt | sed 's/.*_n\([0-9]*\).txt/\1/' | sort -n | tail -1); n24=$((3*n16))
[ -f found/W_24_3_n$n24.txt ] || python3 -I code/product.py found/W_16_3_n$n16.txt 24 found/W_24_3_n$n24.txt
code/verify_found.sh > VERIFY.txt; echo "failing lines: $(grep -vc "bfcheck=VALID vdw_verify=VALID indep=VALID vdw_check=\[A=PASS B=PASS" VERIFY.txt)"; true
