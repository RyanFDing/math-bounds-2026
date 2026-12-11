# review3: split P into pieces covering a fundamental sector of C6 = <W, -I> (W: integer isometry, W^2+W+I=0, W permutes H).
# f(c) = a.c with a fixed rational vector; u0=f(c), u1=f(Wc), u2=f(W^2c), u0+u1+u2=0.  Sector S = {u0>=u1>=u2}: the six images of S
# under C6 are the six orderings of (u0,u1,u2), so every point of R^10 has an image in S.  S is cut further by u1 - k u0 for k in KS.
import json, sys
from fractions import Fraction as F
sys.path.insert(0, 'lrs'); from mkine import load, rows_for_P, write_ine
d, G = load('../prestige-geo/chrom/covrad/outL10_28812/L10_28812.covrad.json')
H = [list(map(int, h)) for h in d['facet_vectors']]
W = json.load(open('../prestige-geo/chrom/W_isometry.json'))['W']; n = 10
a = [3, -7, 5, 2, -11, 13, 1, -4, 9, 6]
aW = [sum(a[i]*W[i][j] for i in range(n)) for j in range(n)]          # u1 = aW.c
aW2 = [sum(aW[i]*W[i][j] for i in range(n)) for j in range(n)]        # u2 = aW2.c
assert all(a[j] + aW[j] + aW2[j] == 0 for j in range(n))
P = rows_for_P(G, H)
def row(coef): return [F(0)] + [F(x) for x in coef]
s1 = row([a[j]-aW[j] for j in range(n)])          # u0 - u1 >= 0
s2 = row([aW[j]-aW2[j] for j in range(n)])        # u1 - u2 >= 0
KS = [None, F(2, 5), F(-1, 10), None]             # pieces: u1 >= k_hi u0 ... u1 <= k_lo u0
for p in range(3):
    rows = P + [s1, s2]
    hi, lo = KS[p], KS[p+1]
    if hi is not None: rows.append(row([hi*a[j] - aW[j] for j in range(n)]))   # u1 <= hi u0
    if lo is not None: rows.append(row([aW[j] - lo*a[j] for j in range(n)]))   # u1 >= lo u0
    write_ine(rows, n, 'big/piece%d.ine' % p)
json.dump({'a': a, 'aW': aW, 'aW2': aW2, 'KS': [str(k) for k in KS]}, open('lrs/sector.json', 'w'))
print('ok', len(P))
