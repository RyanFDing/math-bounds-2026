# (iii) listed centres pairwise distinct modulo K12: reduce a/den to common denominator 45 and residues mod 45.
import numpy as np, sys
S=sys.argv[1]
C=np.loadtxt(S+'/centres.txt',dtype=np.int64)
den=C[:,1]; a=C[:,3:]
assert ((45 % den)==0).all()
r=(a*(45//den)[:,None]) % 45
u,cnt=np.unique(r,axis=0,return_counts=True)
print('centres',len(C),'distinct mod K12',len(u),'max multiplicity',cnt.max())
# also: is each centre's denominator exact (z not of smaller denominator)? report gcd structure per type
from math import gcd
for t in range(4):
    m=C[:,0]==t; g=np.gcd.reduce(np.concatenate([a[m],den[m][:,None]],axis=1),axis=1)
    print('type',t,'count',m.sum(),'den',np.unique(den[m]),'gcd(a,den) values',np.unique(g))
# deep centres in K12*: G12 z integral
G=np.array([list(map(int,l)) for l in [__import__('json').load(open('../../r12/records/chi14/k12_holes.json'))['gram']][0]],dtype=np.int64)
m=C[:,0]==0
print('deep: G z integral for all:', bool(((a[m]@G.T) % 3 == 0).all()))
m=C[:,0]==1
print('shallow: G z integral for all:', bool(((a[m]@G.T) % 3 == 0).all()))
