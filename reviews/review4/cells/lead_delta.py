# Lead's own quick recheck of delta_l^2 = dist(c_l, K12*)^2 (exact Fraction Fincke-Pohst on the dual Gram 3 G^{-1}).
import json, sys
from fractions import Fraction as F
sys.path.insert(0,'.')
L=json.load(open('../../r12/records/chi14/lattice14.json'))
G=[[F(x) for x in r] for r in L['gram']]
G12=[r[:12] for r in G[:12]]
import flint
Gi=flint.fmpq_mat([[int(x) for x in r] for r in G12]).inv()
H=[[F(int((3*Gi[i,j]).p),int((3*Gi[i,j]).q)) for j in range(12)] for i in range(12)]
assert all(x.denominator==1 for r in H for x in r)
n=12
d=[None]*n; m=[[F(0)]*n for _ in range(n)]
for i in range(n):
    d[i]=H[i][i]-sum(d[k]*m[k][i]**2 for k in range(i))
    for j in range(i+1,n): m[i][j]=(H[i][j]-sum(d[k]*m[k][i]*m[k][j] for k in range(i)))/d[i]
from math import isqrt, floor, ceil
def closest(t, B0):
    best=[None]; x=[0]*n
    def rec(k,B):
        c=t[k]-sum(m[k][j]*(x[j]-t[j]) for j in range(k+1,n))
        s=B/d[k]; r=isqrt(s.numerator*s.denominator)//s.denominator+2
        for v in range(ceil(c-r),floor(c+r)+1):
            u=d[k]*(v-c)**2
            if u>B: continue
            x[k]=v
            if k==0:
                val=B0-(B-u)
                if best[0] is None or val<best[0]: best[0]=val
            else: rec(k-1,B-u)
    rec(n-1,B0); return best[0]
for name,col in [('b13',[G[i][12] for i in range(12)]),('b14',[G[i][13] for i in range(12)]),('b13+b14',[G[i][12]+G[i][13] for i in range(12)])]:
    # c = G12^{-1} col ; dual coords t = G12 c = col ; dist^2 = (1/3) min_m (t-m)^T H (t-m)
    print(name,'dist(c,K12*)^2 =',closest(col,F(3))/3)   # search radius^2 3 in H-norm = 1 in true norm
