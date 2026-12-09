#!/bin/sh
cd /home/user/idea-loop/prestige-geo/gos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 symgen2.py $1 $2 300 23 camp2 > camp2/$1x$2.log 2>&1
