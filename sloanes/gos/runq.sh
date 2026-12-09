#!/bin/sh
# resumable queue: runq.sh <camp> <queuefile> <P> <script>  ; skips cells whose log already has DONE
cd /home/user/idea-loop/prestige-geo/gos
camp=$1; q=$2; P=$3; s=$4
while read a b c dd; do
  if [ -n "$dd" ]; then L=$camp/${a}x${dd}_from$b.log; else L=$camp/${a}x$b.log; fi
  grep -q DONE $L 2>/dev/null || echo "$a $b $c $dd" | sed "s/ *$//"
done < $q | xargs -P $P -L 1 ./$s
echo ALLDONE > $camp/ALLDONE
