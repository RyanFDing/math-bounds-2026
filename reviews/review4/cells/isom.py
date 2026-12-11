# Find, for each deep (resp. shallow) cell j, an affine map phi(x) = U x + b with U integer, U^T G U = G (an isometry of K12
# onto itself composed with a translation by b in Z^12 = K12) and phi(P_ref) = P_j as point sets.  Then cell j is congruent to
# the reference cell by a lattice-preserving map: same normalised volume, facets correspond.  Backtracking on squared distances.
import numpy as np, sys, json
from fractions import Fraction as F
import flint
G=np.array([[int(x) for x in r] for r in json.load(open('../../r12/records/chi14/k12_holes.json'))['gram']],dtype=np.int64)
def dist_matrix(P):
    D=P[:,None,:]-P[None,:,:]
    return np.einsum('abi,ij,abj->ab',D,G,D)
def affine_basis(P):
    sel=[0]; 
    for i in range(1,len(P)):
        M=flint.fmpz_mat([[int(x) for x in (P[k]-P[0])] for k in sel[1:]+[i]])
        if M.rank()==len(sel): sel.append(i)
        if len(sel)==13: break
    assert len(sel)==13
    return sel
def find_map(P0,Pj,base=None,D0=None,Dj=None):
    if base is None: base=affine_basis(P0)
    if D0 is None: D0=dist_matrix(P0)
    if Dj is None: Dj=dist_matrix(Pj)
    setj=set(map(tuple,Pj.tolist()))
    S=np.array([P0[b]-P0[base[0]] for b in base[1:]],dtype=np.int64)   # 12x12
    Sinv=flint.fmpq_mat(flint.fmpz_mat(S.tolist())).inv()
    # distance profile multisets for quick pruning
    prof0=[tuple(sorted(D0[i])) for i in range(len(P0))]
    profj=[tuple(sorted(Dj[i])) for i in range(len(Pj))]
    img=[]
    def rec(k):
        if k==13:
            T=np.array([Pj[img[i]]-Pj[img[0]] for i in range(1,13)],dtype=np.int64)
            # U (S^T) = T^T  i.e. U = T^T S^{-T}
            U=(flint.fmpq_mat(flint.fmpz_mat(T.T.tolist()))*Sinv.transpose())
            Ui=[[U[i,j] for j in range(12)] for i in range(12)]
            if any(x.q!=1 for r in Ui for x in r): return None
            Un=np.array([[int(x.p) for x in r] for r in Ui],dtype=np.int64)
            if not (Un.T@G@Un==G).all(): return None
            b=Pj[img[0]]-Un@P0[base[0]]
            imgs=(P0@Un.T)+b
            if set(map(tuple,imgs.tolist()))!=setj: return None
            return Un,b
        s=base[k]
        for t in range(len(Pj)):
            if t in img: continue
            if profj[t]!=prof0[s]: continue
            if all(Dj[t,img[i]]==D0[s,base[i]] for i in range(k)):
                img.append(t); r=rec(k+1)
                if r is not None: return r
                img.pop()
        return None
    return rec(0)
if __name__=='__main__':
    S=sys.argv[1]; lo,hi=int(sys.argv[2]),int(sys.argv[3]); ref=int(sys.argv[4])
    off=np.load(S+'/offsets.npy'); pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12).astype(np.int64)
    P0=pts[off[ref]:off[ref+1]]; base=affine_basis(P0); D0=dist_matrix(P0)
    out={}
    for j in range(lo,hi):
        Pj=pts[off[j]:off[j+1]]
        r=find_map(P0,Pj,base,D0)
        assert r is not None, ('no map', j)
        out[j]={'U':r[0].tolist(),'b':r[1].tolist()}
    json.dump({'ref':ref,'maps':out},open(sys.argv[5],'w'))
    print('all',hi-lo,'cells mapped from ref',ref)
