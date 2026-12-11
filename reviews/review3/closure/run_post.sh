#!/bin/bash
# review3: post-processing after mplrs finished (run from review3/)
set -e
python3 lrs/parse.py big/L10P.ext big/all.npy 4 > closure/parse.log 2>&1
python3 closure/check_list.py big/all.npy big/reps.npy > closure/check_list.log 2>&1
for w in 0 1 2 3; do python3 closure/closure.py big/all.npy big/reps.npy $w 4 closure/closure_w$w.json > closure/closure_w$w.log 2>&1 & done
wait
python3 - <<'PY' > closure/closure_summary.log
import json
t = {}
for w in range(4):
    d = json.load(open('closure/closure_w%d.json' % w))
    for k in ('reps', 'edges', 'missing', 'fallback', 'nonvertex'): t[k] = t.get(k, 0) + d.get(k, 0)
    t['max_tight'] = max(t.get('max_tight', 0), d['max_tight']); t['all_done'] = t.get('all_done', True) and d.get('done', False)
    t['max_sec'] = max(t.get('max_sec', 0), d['sec'])
print(json.dumps(t, indent=1))
PY
cat closure/closure_summary.log
