# Exact arithmetic checks of the constants (own code): s2 from the Schur complement of G w.r.t. its leading 8x8 block,
# U = 4 (R9^2 + s2/12), the strip bound for R(L10)^2, and margins.
import sys; sys.path.insert(0, '.')
from lattools import *
G = load_gram('/home/user/idea-loop/prestige-geo/chrom/lattice_28812.json')
A = [r[:8] for r in G[:8]]
Ainv_cols = []
for k in (8, 9):
    Ainv_cols.append(solve_exact(A, [G[i][k] for i in range(8)]))
Sch = [[G[8 + a][8 + b] - sum(G[8 + a][i] * Ainv_cols[b][i] for i in range(8)) for b in range(2)] for a in range(2)]
print('Schur complement (layer Gram):', [[str(x) for x in r] for r in Sch])
s2 = Sch[0][0]
R9 = F(32730481, 20793600)
U = 4 * (R9 + s2 / 12)
print('s2 =', s2, ' U =', U, float(U), ' U == 34294333/5198400:', U == F(34294333, 5198400))
print('strip bound R10^2 <=', R9 + s2 / 12, float(R9 + s2 / 12))
print('Lw - U =', F(33, 5) - U, float(F(33, 5) - U), '  allowed excess of R9^2:', (F(33, 5) - U) / 4, float((F(33, 5) - U) / 4))
print('7 - U =', 7 - U, float(7 - U))
import math
print('(sqrt(Lw)+sqrt(U))^2 =', (math.sqrt(6.6) + math.sqrt(float(U))) ** 2, '<= 27')
