# Own exact verification of a facet list (from lrs H-representation) for a cell conv(P):
#  (a) every listed inequality is valid on P, its tight set affinely spans a hyperplane (rank 11 differences);
#  (b) tight-set sizes (simplicial?); (c) ridge closure: every 11-subset of a simplicial facet lies in exactly 2 listed facets
#      (=> list complete, by connectivity of the facet graph); (d) own exact normalised volume = sum over facets of |det(F - z)|
#      with z = centre strictly inside every facet inequality (pyramid decomposition), compared to lrs.
import sys, numpy as np
from fractions import Fraction as Fr
from itertools import combinations
import flint
def parse_lrs_H(fn):
    rows=[]; inside=False; buf=[]
    for l in open(fn):
        if l.startswith('begin'): inside=True; continue
        if l.startswith('end'): break
        if not inside or l.startswith('*'): continue
        toks=l.split()
        if len(toks)==3 and toks[2] in ('rational','integer'): continue
        buf += toks
        if len(buf)>=13: rows.append([Fr(t) for t in buf[:13]]); buf=buf[13:]
    assert not buf
    return rows
def check(P, z, H, verbose=True):
    # P: int array (m,12); z: Fractions (12); H: list of 13-vectors b + a.x >= 0
    m=len(P); n=12
    Hi=[]
    for h in H:
        L=1
        for x in h: L = L*x.denominator//np.gcd(L, x.denominator)
        Hi.append([int(x*L) for x in h])
    Hi=np.array(Hi, dtype=object)
    Pa=np.concatenate([np.ones((m,1),dtype=object), P.astype(object)],axis=1)
    V=Pa.dot(Hi.T)   # m x f exact ints
    assert (V>=0).all(), 'invalid inequality'
    tight=[tuple(np.nonzero(V[:,j]==0)[0]) for j in range(len(H))]
    sizes={}
    for t in tight: sizes[len(t)]=sizes.get(len(t),0)+1
    # affine rank of each tight set = 11 (exact via flint)
    for t in tight:
        D=flint.fmpz_mat([[int(P[i][k]-P[t[0]][k]) for k in range(n)] for i in t[1:]])
        assert D.rank()==n-1, 'tight set not a hyperplane'
    # distinct facets
    assert len(set(tight))==len(tight), 'duplicate facet'
    simplicial = all(len(t)==n for t in tight)
    res={'nfacets':len(H),'sizes':sizes,'simplicial':simplicial}
    if simplicial:
        ridge={}
        for t in tight:
            for r in combinations(t,n-1): ridge[r]=ridge.get(r,0)+1
        cnt={}
        for v in ridge.values(): cnt[v]=cnt.get(v,0)+1
        res['ridge_counts']=cnt
        # z strictly inside each facet inequality
        zs=[Fr(1)]+list(z)
        for h in H: assert sum(a*b for a,b in zip(h,zs))>0, 'centre not interior'
        # pyramid volumes: |det(p_i - z)| for the 12 facet vertices; z has denominator den -> scale
        den=1
        for x in z: den=den*x.denominator//np.gcd(den,x.denominator)
        zi=[int(x*den) for x in z]
        tot=0
        for t in tight:
            M=flint.fmpz_mat([[int(P[i][k])*den-zi[k] for k in range(n)] for i in t])
            tot+=abs(int(M.det()))
        res['nvol']=Fr(tot, den**n)
    return res, tight
if __name__=='__main__':
    S=sys.argv[1]; idx=int(sys.argv[2]); lrsfile=sys.argv[3]
    out=np.loadtxt(S+'/all.out',dtype=np.int64); off=np.load(S+'/offsets.npy')
    pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12)
    P=pts[off[idx]:off[idx+1]].astype(np.int64)
    cen=[l.split() for l in open(S+'/centres.txt')][idx]
    den=int(cen[1]); z=[Fr(int(a),den) for a in cen[3:]]
    H=parse_lrs_H(lrsfile)
    res,_=check(P,z,H); print(idx, res)
