#!/bin/bash
# restart ftw from the current best file with a new seed each time it stalls. usage: loop.sh r startfile tag P prepend iters seed0
r=$1; cur=$2; tag=$3; P=$4; pre=$5; it=$6; sd=$7
L=../logs
while true; do
  ./ftw $cur $r 20000 $it $sd $L/${tag}_s$sd $P $pre >> $L/$tag.log 2>&1
  b=$L/${tag}_s${sd}_best.txt
  if [ -f $b ]; then nb=$(awk 'NR==1{print $1}' $b); nc=$(awk 'NR==1{print $1}' $cur); if [ $nb -gt $nc ]; then cur=$b; cp $b ../cands/; fi; fi
  echo "LOOP seed $sd cur $cur" >> $L/$tag.log
  sd=$((sd+1))
done
