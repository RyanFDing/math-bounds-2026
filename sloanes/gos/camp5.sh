#!/bin/sh
cd /home/user/idea-loop/prestige-geo/gos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 symgen.py $1 $2 900 41 camp5 > camp5/$1x$2.log 2>&1
