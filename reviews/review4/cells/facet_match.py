# Face-to-face check of the whole K12-periodic Delaunay tiling given by the certificate.
# Every facet of every cell (mod K12 translation) must occur exactly twice (once from each side).  With Claim 1 (interior
# disjointness, from emptiness) this proves the cells cover R^12 (union closed, no boundary off the codim-2 skeleton).
# Facets: simplex cells -> 13 facets from their 13 vertices; deep / shallow cells -> facets of the reference cell (validated lrs
# list, completeness by ridge check in ref_cell_check.py) transported by the exact lattice isometries in isom_*.json.
import sys, json, lzma, numpy as np
sys.path.insert(0,'.')
from facets_check import parse_lrs_H
S=sys.argv[1]
off=np.load(S+'/offsets.npy'); pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12).astype(np.int64)
B=32; OFF=16
W=B**np.arange(11,-1,-1,dtype=np.int64)
def enc(X):  # X (..., 12) ints in [-16,15] -> int64 keys preserving lexicographic order
    assert X.min()>=-OFF and X.max()<B-OFF
    return ((X+OFF)*W).sum(-1)
def canon_simplicial(F):  # F (N,12,12) -> (N,11) int64 canonical keys
    k=enc(F); a=np.argmin(k,axis=1)
    base=F[np.arange(len(F)),a][:,None,:]
    R=F-base; kk=np.sort(enc(R),axis=1)
    assert (kk[:,0]==enc(np.zeros(12,dtype=np.int64))).all()
    return kk[:,1:]
keys=[]; nonsimp={}
# simplex cells
Ps=pts[off[476]:].reshape(-1,13,12)
for j in range(13):
    F=np.delete(Ps,j,axis=1)
    keys.append(canon_simplicial(F))
print('simplex-cell facets',13*len(Ps))
def ref_tight(idx):
    tmp=S+'/tmp_lrs_%d.txt'%idx
    open(tmp,'w').write(lzma.open(S+'/lrs/c%d.lrs.xz'%idx,'rt').read())
    H=parse_lrs_H(tmp); P=pts[off[idx]:off[idx+1]]
    T=[]
    for h in H:
        L=1
        for x in h: L=L*x.denominator//np.gcd(L,x.denominator)
        a=np.array([int(x*L) for x in h],dtype=object)
        v=a[0]+P.astype(object).dot(a[1:]); assert (v>=0).all()
        T.append(tuple(np.nonzero(v==0)[0]))
    return T
for name,ref,fn in [('deep',0,'isom_deep.json'),('shallow',252,'isom_shallow.json')]:
    T=ref_tight(ref); P0=pts[off[ref]:off[ref+1]]
    maps=json.load(open(fn)); assert maps['ref']==ref
    simpT=np.array([t for t in T if len(t)==12]); other=[t for t in T if len(t)!=12]
    nf=0
    for j,mp in maps['maps'].items():
        U=np.array(mp['U'],dtype=np.int64); b=np.array(mp['b'],dtype=np.int64)
        Pj=P0@U.T+b
        # sanity: Pj equals the enumerated vertex set of cell j
        E=pts[off[int(j)]:off[int(j)+1]]
        assert set(map(tuple,Pj.tolist()))==set(map(tuple,E.tolist()))
        if len(simpT): keys.append(canon_simplicial(Pj[simpT])); nf+=len(simpT)
        for t in other:
            X=Pj[list(t)]; k=enc(X); base=X[np.argmin(k)]; kk=tuple(sorted(enc(X-base).tolist()))
            nonsimp[kk]=nonsimp.get(kk,0)+1; nf+=1
    print(name,'cells',len(maps['maps']),'facets',nf,'(simplicial per cell %d, other %d)'%(len(simpT),len(other)))
K=np.concatenate(keys); print('total simplicial facets',len(K))
Kv=np.ascontiguousarray(K).view(np.dtype((np.void,K.dtype.itemsize*K.shape[1]))).ravel()
u,c=np.unique(Kv,return_counts=True)
vals,cc=np.unique(c,return_counts=True)
print('simplicial facet classes',len(u),'multiplicity histogram',dict(zip(vals.tolist(),cc.tolist())))
nv={}
for v in nonsimp.values(): nv[v]=nv.get(v,0)+1
print('non-simplicial facet classes',len(nonsimp),'multiplicity histogram',nv)
ok=(set(vals.tolist())=={2}) and (set(nv.keys())<= {2})
print('FACE-TO-FACE', 'PASS' if ok else 'FAIL')
