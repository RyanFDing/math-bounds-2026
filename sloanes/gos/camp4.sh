#!/bin/sh
cd /home/user/idea-loop/prestige-geo/gos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 symweil.py $1 $2 300 31 camp4 > camp4/$1x$2.log 2>&1
