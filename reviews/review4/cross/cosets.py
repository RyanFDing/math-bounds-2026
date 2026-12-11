"""Task 4: K12*/K12 cosets, exact minimal norm of each coset, and exact hole data at the deepest points."""
import sys, json
sys.path.insert(0, '/home/user/idea-loop/review4/cross')
from common import *
from confirm import confirm, E

G, _ = load_gram()
Gi = inv_frac(G)
gens = [tuple(Gi[i][j] % 1 for j in range(12)) for i in range(12)]   # dual basis vectors G^{-1} e_i mod Z^12
def add(a, b): return tuple((x + y) % 1 for x, y in zip(a, b))
zero = tuple(F(0) for _ in range(12))
group = {zero}; fr = [zero]
while fr:
    new = []
    for a in fr:
        for g in gens:
            b = add(a, g)
            if b not in group: group.add(b); new.append(b)
    fr = new
print('|K12*/K12| =', len(group))
def min_norm(z):
    R = F(4, 3)
    while True:
        pts = E.exact(list(z), R)
        if pts:
            m = min(q for u, q in pts)
            return m, [u for u, q in pts if q == m]
        R += F(2, 3)
tally = {}; rows = []
for z in sorted(group):
    m, arg = min_norm(z)
    tally[m] = tally.get(m, 0) + 1
    rows.append((z, m, len(arg)))
print('coset min norms (min norm: #cosets):', {str(k): v for k, v in sorted(tally.items())})
print('#minimal vectors per coset by min norm:', {str(m): sorted({k for z, mm, k in rows if mm == m}) for m in tally})
# exact hole data at points of K12* whose distance^2 to K12 is the largest value (8/3 expected) and at 2
out = {}
for target in sorted(tally)[-2:]:
    stats = {}
    for z, m, k in rows:
        if m != target: continue
        r = confirm(list(z), m)
        s = (r['nP'], r['rank'], r['interior'], r['n_inside'])
        stats[s] = stats.get(s, 0) + 1
    print('dist^2 =', target, ': (|P_z|, rank, z in int conv P_z, #inside) ->', stats)
json.dump([{'z': [str(t) for t in z], 'min_norm': str(m), 'n_min': k} for z, m, k in rows],
          open('/home/user/idea-loop/review4/cross/cosets.json', 'w'))
