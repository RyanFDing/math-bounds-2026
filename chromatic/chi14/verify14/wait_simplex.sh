#!/bin/bash
# check at most every 10 minutes, up to 60 minutes, for all centres_file entries of k12_holes.json (and >= 4 types)
D=/home/user/idea-loop/r12/records/chi14
for k in 0 1 2 3 4 5 6; do
  r=$(python3 -c "
import json,os
d=json.load(open('$D/k12_holes.json'))
fs=[t['centres_file'] for t in d['types'] if 'centres_file' in t]
ok=len(d['types'])>=4 and all(os.path.exists(os.path.join('$D',f)) for f in fs)
print('READY' if ok else 'MISSING', len(d['types']), fs)
" 2>&1)
  echo "$(date +%H:%M:%S) check $k: $r"
  case "$r" in READY*) exit 0;; esac
  [ $k -lt 6 ] && sleep 600
done
echo "$(date +%H:%M:%S) GAVE UP after 60 minutes"
