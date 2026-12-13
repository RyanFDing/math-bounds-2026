#!/bin/bash
# pure ftw4 short restarts from the current best (no LNS/repair). usage: loop7.sh r startfile tag P iters seed0
r=$1; cur=$2; tag=$3; P=$4; it=$5; sd=$6
L=../logs
len(){ awk 'NR==1{print $1}' $1; }
while true; do
  pre=$((sd%2)); tbs=(10 5 20); tb=${tbs[$(( (sd/2)%3 ))]}; Ks=(500 200 2000); K=${Ks[$((sd%3))]}
  ./ftw4 $cur $r 20000 $it $sd $L/${tag}_s $P $pre $tb 1000000 $K > $L/${tag}_last.log 2>&1
  b=$L/${tag}_s_best.txt
  if [ -f $b ] && [ $(len $b) -gt $(len $cur) ]; then n=$(len $b); cp $b ../cands/${tag}_n$n.txt; cur=../cands/${tag}_n$n.txt; echo "NEW $n seed $sd pre $pre tb $tb K $K $(date -u +%H:%M)" >> $L/$tag.log; fi
  rm -f $b $L/${tag}_s_near.txt
  sd=$((sd+1))
  if [ $((sd%20)) -eq 0 ]; then echo "seed $sd cur $(len $cur) $(date -u +%H:%M)" >> $L/$tag.log; fi
done
