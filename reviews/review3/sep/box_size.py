import math
from fractions import Fraction as F
from exactlib import *
L11 = load('d11/lattice_115248.json'); G11 = gram_of(L11['gram']); S11 = L11['sub']
Gs = congruence([[F(x) for x in r] for r in S11], G11)
for d in (F(3,4), F(99,100)):
    T, G = lll_gram(Gs, d)
    Gi = inverse(G)
    b = [math.isqrt(math.floor(28 * Gi[i][i])) for i in range(11)]
    print(d, b, math.prod(2*x+1 for x in b))
