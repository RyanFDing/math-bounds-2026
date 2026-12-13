#!/bin/bash
# restart ftw2 from the current best file with a new seed each time it stalls; odd seeds add points alternately at front/back,
# tenure base cycles 10,5,20. usage: loop2.sh r startfile tag P iters seed0
r=$1; cur=$2; tag=$3; P=$4; it=$5; sd=$6
L=../logs
while true; do
  pre=$((sd%2)); tbs=(10 5 20); tb=${tbs[$(( (sd/2)%3 ))]}
  echo "LOOP start seed $sd pre $pre tb $tb cur $cur $(date -u +%H:%M)" >> $L/$tag.log
  ./ftw2 $cur $r 20000 $it $sd $L/${tag}_s$sd $P $pre $tb >> $L/$tag.log 2>&1
  b=$L/${tag}_s${sd}_best.txt
  if [ -f $b ]; then nb=$(awk 'NR==1{print $1}' $b); nc=$(awk 'NR==1{print $1}' $cur); if [ $nb -gt $nc ]; then cur=$b; cp $b ../cands/; fi; fi
  sd=$((sd+1))
done
