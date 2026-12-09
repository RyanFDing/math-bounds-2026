"""Projective (anti)unitary symmetry group of the exact 6x48 packing. A symmetry fixes the standard basis
(only basis unbiased to all others), so it is monomial: M = D P (optionally composed with conjugation).
Enumerate P (720) x image of the all-ones line (42) x conj (2); count those mapping the 42 flat lines onto themselves."""
import numpy as np, itertools
p=7; lg={pow(3,k,p):k for k in range(6)}; xs=np.arange(1,7)
F=np.array([[np.exp(2j*np.pi*(j*lg[x]/6 + c*x/7)) for x in xs] for c in range(7) for j in range(6)])/np.sqrt(6)
def lineset_match(V):
    G=np.abs(F.conj()@V.T)
    return np.all(np.isclose(G.max(axis=0),1,atol=1e-9))
cnt={0:0,1:0}
for conj in (0,1):
    for perm in itertools.permutations(range(6)):
        P=np.eye(6)[list(perm)]
        for t in range(42):
            D=F[t]*np.sqrt(6)
            V=(F.conj() if conj else F)@P.T*D   # rows transformed: v -> D * (P v)
            if lineset_match(V): cnt[conj]+=1
print("unitary symmetries (as maps on lines):",cnt[0]," antiunitary:",cnt[1]," total:",cnt[0]+cnt[1])
