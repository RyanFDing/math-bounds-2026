#!/bin/sh
cd /home/user/idea-loop/prestige-geo/gos
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 nbr.py $1 $2 $3 $4 400 5 camp3 > camp3/$1x$4_from$2.log 2>&1
