# tests of dd.py: cube, cross-polytope, random point sets vs brute force facets and volumes
import numpy as np, itertools, random, flint
from dd import polytope_facets, pulling_simplices
from math import factorial
def brute_facets(P):
    P=np.asarray(P); n=P.shape[1]; res=set()
    for c in itertools.combinations(range(len(P)),n):
        M=flint.fmpz_mat([[1]+list(map(int,P[i])) for i in c])
        # hyperplane through c: null vector of M (n x (n+1))
        if M.rank()<n: continue
        # find integer normal via cofactors
        rows=[[1]+list(map(int,P[i])) for i in c]
        a=[(-1)**j*int(flint.fmpz_mat([[r[k] for k in range(n+1) if k!=j] for r in rows]).det()) for j in range(n+1)]
        vals=[sum(x*y for x,y in zip(a,[1]+list(map(int,p)))) for p in P]
        if all(v>=0 for v in vals) or all(v<=0 for v in vals):
            res.add(tuple(i for i,v in enumerate(vals) if v==0))
    return res
def vol(P,simp):
    return sum(abs(int(flint.fmpz_mat([[int(P[s[k]][j]-P[s[0]][j]) for j in range(P.shape[1])] for k in range(1,len(s))]).det())) for s in simp)
cube=np.array(list(itertools.product([0,1],repeat=4)))
f,_=polytope_facets(cube); assert len(f)==8 and set(f)==brute_facets(cube); assert vol(cube,pulling_simplices(cube))==factorial(4)
cr=np.array([e for i in range(4) for e in (np.eye(4,dtype=int)[i],-np.eye(4,dtype=int)[i])])
f,_=polytope_facets(cr); assert len(f)==16; assert vol(cr,pulling_simplices(cr))==16
random.seed(1)
for t in range(30):
    n=random.choice([3,4,5]); P=np.array([[random.randint(-2,2) for _ in range(n)] for _ in range(random.randint(n+2,n+9))])
    P=np.unique(P,axis=0)
    if flint.fmpz_mat([list(map(int,p-P[0])) for p in P[1:]]).rank()<n: continue
    f,_=polytope_facets(P)
    # DD returns facets of the hull; non-vertex points may be included in tight sets: compare tight sets with brute
    assert set(f)==brute_facets(P), (t,)
    # volume: pulling triangulation vs brute (sum over facets pyramids from a vertex is same method) -> compare with lrs-free check:
    # compare with volume via random different pull order
    perm=np.random.RandomState(t).permutation(len(P)); P2=P[perm]
    assert vol(P,pulling_simplices(P))==vol(P2,pulling_simplices(P2))
print('dd tests OK')
