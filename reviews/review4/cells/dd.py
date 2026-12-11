# Own exact double description (Motzkin) + polytope facets / volume utilities (Python ints only).
import numpy as np
from math import gcd
from functools import reduce
import flint
def _norm(v):
    g=reduce(gcd,(abs(x) for x in v),0)
    return tuple(x//g for x in v) if g>1 else tuple(v)
def cone_facets(R):
    """R: list of integer rays (tuples) spanning R^d (full-dim pointed cone). Returns list of (a, tightmask) with a.r >= 0 for all r,
    the facets of cone(R). Combinatorial adjacency test."""
    m=len(R); d=len(R[0])
    # initial basis
    sel=[]
    for i in range(m):
        M=flint.fmpz_mat([list(R[k]) for k in sel+[i]])
        if M.rank()==len(sel)+1: sel.append(i)
        if len(sel)==d: break
    assert len(sel)==d, 'not full dim'
    B=flint.fmpz_mat([list(R[k]) for k in sel])
    Binv=B.inv()   # fmpq
    # facets of simplicial cone: columns of B^{-1}: a_j . r_k = delta_jk
    H=[]
    den=1
    for j in range(d):
        col=[Binv[i,j] for i in range(d)]
        L=reduce(lambda a,b:a*b//gcd(a,b),[int(x.q) for x in col],1)
        a=_norm([int(x*L) for x in col])
        H.append(a)
    done=list(sel)
    def dot(a,r): return sum(x*y for x,y in zip(a,r))
    tight=[]
    for a in H:
        msk=0
        for k in done:
            if dot(a,R[k])==0: msk|=1<<k
        tight.append(msk)
    for i in range(m):
        if i in sel: continue
        r=R[i]
        s=[dot(a,r) for a in H]
        pos=[k for k in range(len(H)) if s[k]>0]; neg=[k for k in range(len(H)) if s[k]<0]; zer=[k for k in range(len(H)) if s[k]==0]
        newH=[H[k] for k in pos]+[H[k] for k in zer]
        newT=[tight[k] for k in pos]+[tight[k]|(1<<i) for k in zer]
        if neg:
            for p in pos:
                for q in neg:
                    Z=tight[p]&tight[q]
                    if bin(Z).count('1')<d-2: continue
                    ok=True
                    for k in range(len(H)):
                        if k!=p and k!=q and (tight[k]&Z)==Z: ok=False; break
                    if not ok: continue
                    a=_norm([s[p]*y-s[q]*x for x,y in zip(H[p],H[q])])   # s_p*a_q - s_q*a_p, both coeffs >0
                    newH.append(a); newT.append(Z|(1<<i))
        H,tight=newH,newT
        done.append(i)
    return list(zip(H,tight))
def affine_coords(P):
    """P: int array (k, n) of points; return integer coordinates of P in an affine-injective projection to dim = affine rank."""
    P=np.asarray(P,dtype=object); D=(P[1:]-P[0])
    M=flint.fmpz_mat([[int(x) for x in r] for r in D]) if len(D) else None
    r=M.rank() if M is not None else 0
    # choose r columns giving rank r
    cols=[]
    for c in range(P.shape[1]):
        T=flint.fmpz_mat([[int(D[i][cc]) for cc in cols+[c]] for i in range(len(D))])
        if T.rank()==len(cols)+1: cols.append(c)
        if len(cols)==r: break
    return P[:,cols], r
def polytope_facets(P):
    """vertex subsets (tuples of indices) of the facets of conv(P), P integer points; also returns affine dim."""
    Q,r=affine_coords(P)
    if r==0: return [],0
    R=[tuple([1]+[int(x) for x in q]) for q in Q]
    F=cone_facets(R)
    out=[]
    for a,msk in F:
        out.append(tuple(i for i in range(len(P)) if (msk>>i)&1))
    return out,r
def pulling_simplices(P, idx=None):
    """Triangulation of conv(P) by pulling (generic; facets by own DD). Returns list of index tuples (dim+1 each)."""
    if idx is None: idx=tuple(range(len(P)))
    sub=np.asarray([P[i] for i in idx],dtype=object)
    Q,r=affine_coords(sub)
    if len(idx)==r+1: return [tuple(idx)]
    facs,_=polytope_facets(sub)
    v=0
    out=[]
    for f in facs:
        if v in f: continue
        for s in pulling_simplices(P, tuple(idx[i] for i in f)):
            out.append((idx[v],)+s)
    return out
