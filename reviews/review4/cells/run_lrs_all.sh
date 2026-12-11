#!/bin/bash
# lrs H-representation + volume for every deep (idx 0..251) and shallow (idx 252..475) cell; outputs xz-compressed.
# usage: run_lrs_all.sh S order(asc|desc); per-index lock dirs make two workers safe.
S=$1; ORD=$2; mkdir -p $S/lrs
if [ ! -f $S/lrs/c475.ext ]; then
python3 - "$S" <<'PY'
import numpy as np, sys
S=sys.argv[1]
off=np.load(S+'/offsets.npy'); pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12)
for idx in range(476):
    P=pts[off[idx]:off[idx+1]].astype(int)
    with open(S+'/lrs/c%d.ext'%idx,'w') as f:
        f.write('c%d\nV-representation\nbegin\n%d 13 integer\n'%(idx,len(P)))
        for p in P: f.write('1 '+' '.join(map(str,p))+'\n')
        f.write('end\nvolume\n')
PY
fi
if [ "$ORD" = desc ]; then IDX=$(seq 475 -1 0); else IDX=$(seq 0 475); fi
for i in $IDX; do
  mkdir $S/lrs/lock$i 2>/dev/null || continue
  nice -n 5 lrs $S/lrs/c$i.ext 2>/dev/null | xz -1 > $S/lrs/c$i.lrs.xz.tmp && mv $S/lrs/c$i.lrs.xz.tmp $S/lrs/c$i.lrs.xz
done
echo ALLDONE
