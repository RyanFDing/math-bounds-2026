# review3: exact inputs of the 1-dim lamination lemma (own code, Fractions only).
import json
from fractions import Fraction as F
L11 = json.load(open('../prestige-geo/chrom/d11/lattice_115248.json'))
L10 = json.load(open('../prestige-geo/chrom/lattice_28812.json'))
G11 = [[F(x) for x in r] for r in L11['gram']]; G10 = [[F(x) for x in r] for r in L10['gram']]
n = 10
print('G11 symmetric:', all(G11[i][j] == G11[j][i] for i in range(11) for j in range(11)))
print('leading 10x10 block == G10:', all(G11[i][j] == G10[i][j] for i in range(n) for j in range(n)))
def solve(A, b):  # exact Gaussian elimination
    m = len(A); M = [A[i][:] + [b[i]] for i in range(m)]
    for k in range(m):
        p = next(i for i in range(k, m) if M[i][k] != 0); M[k], M[p] = M[p], M[k]
        for i in range(m):
            if i != k and M[i][k] != 0:
                f = M[i][k] / M[k][k]; M[i] = [x - f*y for x, y in zip(M[i], M[k])]
    return [M[i][m] / M[i][i] for i in range(m)]
def leading_minors_positive(A):
    m = len(A); M = [r[:] for r in A]; piv = []
    for k in range(m):
        if M[k][k] <= 0: return False, piv
        piv.append(M[k][k])
        for i in range(k+1, m):
            f = M[i][k] / M[k][k]; M[i] = [x - f*y for x, y in zip(M[i], M[k])]
    return True, piv
print('G10 PD (LDL pivots > 0):', leading_minors_positive(G10)[0])
ok, piv = leading_minors_positive(G11); print('G11 PD:', ok, ' last LDL pivot =', piv[-1])
g = [G11[i][n] for i in range(n)]; q = G11[n][n]
c = solve(G10, g)
t2 = q - sum(gi*ci for gi, ci in zip(g, c))
print('c = G10^-1 g =', [str(x) for x in c])
print('file c_L10coords =', L11.get('c_L10coords'), ' equal:', [str(x) for x in c] == [str(F(x)) for x in L11.get('c_L10coords', [])])
print('t2 = q - g^T G10^-1 g =', t2, '(file t2:', L11.get('t2'), ')  t2>0:', t2 > 0, ' equals last LDL pivot:', t2 == piv[-1])
# reconstruction: Gram of (b_1..b_10, (B c, t)) must equal G11
ok = all(sum(G10[i][k]*c[k] for k in range(n)) == g[i] for i in range(n)) and \
     sum(c[i]*G10[i][j]*c[j] for i in range(n) for j in range(n)) + t2 == q
print('Gram of laminated basis reproduces G11 exactly:', ok)
print('denominators of c:', sorted(set(x.denominator for x in c)))
import sys
if len(sys.argv) > 1:
    R2 = F(sys.argv[1]); U11 = 4*R2 + t2
    print('R2(L10) =', R2, '=> U11 = 4 R2 + t2 =', U11, '~', float(U11), ' <= U=69/10:', U11 <= F(69, 10), ' slack', float(F(69,10)-U11))
    print('max R2(L10) allowed by U=69/10:', (F(69,10)-t2)/4, '~', float((F(69,10)-t2)/4))
