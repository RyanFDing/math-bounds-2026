# Build a flat list of all certificate centres: type_id den Rint a1..a12, where Rint = r2*den^2 (must be an integer).
import json, lzma, sys
from fractions import Fraction as F
D = '../../r12/records/chi14/'
d = json.load(open(D + 'k12_holes.json'))
out = open(sys.argv[1], 'w')
for ti, t in enumerate(d['types']):
    r2 = F(t['r2']); den = int(t['den'])
    R = r2 * den * den
    assert R.denominator == 1, (t['name'], R)
    if 'centres' in t:
        rows = [list(map(int, r)) for r in t['centres']]
    else:
        rows = [list(map(int, l.split())) for l in lzma.open(D + t['centres_file'], 'rt') if l.strip()]
    for r in rows:
        assert len(r) == 12
        out.write('%d %d %d %s\n' % (ti, den, R.numerator, ' '.join(map(str, r))))
    print(ti, t['name'], t['r2'], den, R, len(rows), 'keys', sorted(t.keys()))
