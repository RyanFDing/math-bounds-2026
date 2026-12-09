#!/bin/sh
cd /home/user/idea-loop/prestige-geo/gos
./runq.sh camp1 campaign1.txt 4 camp1.sh
./runq.sh camp3 nbrq.txt 1 nbr.sh &
./runq.sh camp2 campaign2.txt 3 camp2.sh
wait
