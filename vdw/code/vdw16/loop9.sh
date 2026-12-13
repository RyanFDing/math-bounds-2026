#!/bin/bash
# loop9 = loop8 with pool name suffix PT (env) for separate lineages. like loop7, but runs for the same r share a pool: each restart starts from the longest file in ../pool/r<r>_n*.txt
# usage: loop8.sh r startfile tag P iters seed0
r=$1; start=$2; tag=$3; P=$4; it=$5; sd=$6
L=../logs; PO=../pool
len(){ awk 'NR==1{print $1}' $1; }
n=$(len $start); [ -f $PO/r${r}${PT}_n$n.txt ] || cp $start $PO/r${r}${PT}_n$n.txt
while true; do
  cur=$(ls $PO/r${r}${PT}_n*.txt | sort -t n -k2 -V | tail -1); cur=$(for f in $PO/r${r}${PT}_n*.txt; do echo "$(len $f) $f"; done | sort -n | tail -1 | cut -d' ' -f2)
  pre=$((sd%2)); tbs=(10 5 20); tb=${tbs[$(( (sd/2)%3 ))]}; Ks=(500 200 2000); K=${Ks[$((sd%3))]}
  if [ -n "$FIX" ]; then set -- $FIX; pre=$1; tb=$2; K=$3; set -- ; fi
  ./ftw4 $cur $r 20000 $it $sd $L/${tag}_s $P $pre $tb 1000000 $K > $L/${tag}_last.log 2>&1
  b=$L/${tag}_s_best.txt
  if [ -f $b ] && [ $(len $b) -gt $(len $cur) ]; then n=$(len $b); cp $b $PO/r${r}${PT}_n$n.txt; echo "NEW $n seed $sd pre $pre tb $tb K $K $(date -u +%H:%M)" >> $L/$tag.log; fi
  rm -f $b $L/${tag}_s_near.txt
  sd=$((sd+1))
  if [ $((sd%20)) -eq 0 ]; then echo "seed $sd cur $(len $cur) $(date -u +%H:%M)" >> $L/$tag.log; fi
done
