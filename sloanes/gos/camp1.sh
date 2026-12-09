#!/bin/sh
# usage: camp1.sh d n  -> 300 s symgen run
cd /home/user/idea-loop/prestige-geo/gos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 symgen.py $1 $2 300 11 camp1 > camp1/$1x$2.log 2>&1
