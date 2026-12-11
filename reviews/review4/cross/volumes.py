"""Exact cell volumes (lattice coordinates; normalised volume = 12! * vol, so a fundamental domain has 12!).
Simplices: |det|. Other cells: lrs (V-representation, 'volume' option), exact rational output."""
import sys, subprocess, math, os, re
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from common import *
from confirm import confirm
SCR = '/tmp/claude-0/-home-user-idea-loop/2082c71e-7376-5b25-b840-bb05f16373c4/scratchpad/cross/'

def cell_points(z, r2):
    r = confirm(z, r2); assert r['n_inside'] == 0 and r['rank'] == 12
    return r['P']

def norm_volume(P, tag='cell', facets_out=None):
    if len(P) == 13:
        return abs(det_frac([[a - b for a, b in zip(p, P[0])] for p in P[1:]]))
    fn = SCR + tag + '.ext'
    with open(fn, 'w') as f:
        f.write(tag + '\nV-representation\nbegin\n%d 13 integer\n' % len(P))
        for p in P: f.write('1 ' + ' '.join(map(str, p)) + '\n')
        f.write('end\nvolume\n')
    out = subprocess.run(['lrs', fn], capture_output=True, text=True).stdout
    if facets_out:
        open(facets_out, 'w').write(out)
    m = re.search(r'\*Volume=\s*([0-9/]+)', out)
    v = F(m.group(1))
    return v * math.factorial(12)
