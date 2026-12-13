#!/bin/bash
# longest pool file per r (any lineage, by header r)
cd /home/user/idea-loop/vdw16
for r in 14 16 17 23; do echo -n "r$r=$(for f in pool/*.txt; do [ "$(awk 'NR==1{print $2}' $f)" = "$r" ] && awk 'NR==1{print $1}' $f; done | sort -n | tail -1) "; done; echo
