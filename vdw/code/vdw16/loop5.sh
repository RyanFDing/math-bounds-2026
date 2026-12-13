#!/bin/bash
# hybrid driver (ftw4 = ftw3 + conflict list + fast bump, decay K cycling 500,200,2000): (1) lns.py growth from cur; (2) ftw2n from cur (iters per step); (3) on ftw failure, SAT repair of its near-solution.
# usage: loop3.sh r startfile tag P iters seed0
r=$1; cur=$2; tag=$3; P=$4; it=$5; sd=$6
L=../logs
len(){ awk 'NR==1{print $1}' $1; }
upd(){ if [ -f $1 ] && [ $(len $1) -gt $(len $cur) ]; then cp $1 ../cands/${tag}_n$(len $1).txt; cur=../cands/${tag}_n$(len $1).txt; echo "NEW $(len $cur) via $2 $(date -u +%H:%M)" >> $L/$tag.log; fi; }
while true; do
  pre=$((sd%2)); tbs=(10 5 20); tb=${tbs[$(( (sd/2)%3 ))]}
  echo "LOOP seed $sd pre $pre tb $tb K $(( 0 )) cur $(len $cur) $(date -u +%H:%M)" >> $L/$tag.log
  python3 lns.py $cur $r 20000 $sd $L/${tag}_lns$sd 0,300,800 100000 >> $L/$tag.log 2>&1; upd $L/${tag}_lns${sd}_best.txt lns
  Ks=(500 200 2000); K=${Ks[$((sd%3))]}; ./ftw4 $cur $r 20000 $it $sd $L/${tag}_s$sd $P $pre $tb 1000000 $K >> $L/$tag.log 2>&1; upd $L/${tag}_s${sd}_best.txt ftw
  if [ -f $L/${tag}_s${sd}_near.txt ]; then
    python3 repair.py $L/${tag}_s${sd}_near.txt $r $sd $L/${tag}_rep$sd.txt 0,500,1500 200000 >> $L/$tag.log 2>&1; upd $L/${tag}_rep$sd.txt repair
    rm -f $L/${tag}_s${sd}_near.txt
  fi
  sd=$((sd+1))
done
