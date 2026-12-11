# Full own check of one reference cell (deep: idx 0; shallow: idx 252) from its exact vertex set P and centre z:
#  facets: lrs list validated exactly; non-simplicial facets' ridges and triangulations from own DD (dd.py);
#  completeness: every ridge lies in exactly 2 listed facets (facet graph connected => list complete);
#  volume: sum over facets F of sum over own triangulation of F of |det(sigma - z)| (z strictly inside), normalised (12! vol).
import sys, numpy as np, lzma, time
from fractions import Fraction as Fr
from itertools import combinations
import flint
from dd import polytope_facets, pulling_simplices
from facets_check import parse_lrs_H
S=sys.argv[1]; idx=int(sys.argv[2])
off=np.load(S+'/offsets.npy'); pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12).astype(np.int64)
P=pts[off[idx]:off[idx+1]]; m=len(P)
cen=open(S+'/centres.txt').readlines()[idx].split(); den=int(cen[1]); zi=[int(a) for a in cen[3:]]
tmp=S+'/tmp_lrs_%d.txt'%idx; open(tmp,'w').write(lzma.open(S+'/lrs/c%d.lrs.xz'%idx,'rt').read())
H=parse_lrs_H(tmp)
Hi=[]
for h in H:
    L=1
    for x in h: L=L*x.denominator//np.gcd(L,x.denominator)
    Hi.append([int(x*L) for x in h])
Pa=[[1]+list(map(int,p)) for p in P]
tight=[]
for a in Hi:
    vals=[sum(x*y for x,y in zip(a,p)) for p in Pa]
    assert min(vals)>=0
    tight.append(tuple(i for i,v in enumerate(vals) if v==0))
    zval=a[0]*den+sum(x*y for x,y in zip(a[1:],zi)); assert zval>0, 'z not strictly inside'
    assert flint.fmpz_mat([[int(P[i][k]-P[tight[-1][0]][k]) for k in range(12)] for i in tight[-1][1:]]).rank()==11
assert len(set(tight))==len(tight)
t0=time.time()
ridges={}; vol=0; nsimp=0; sizes={}
cacheT={}
for t in tight:
    sizes[len(t)]=sizes.get(len(t),0)+1
    if len(t)==12:
        rl=[tuple(r) for r in combinations(t,11)]; simp=[t]
    else:
        sub=P[list(t)]
        fs,r=polytope_facets(sub); assert r==11
        rl=[tuple(sorted(t[i] for i in f)) for f in fs]
        simp=[tuple(t[i] for i in s) for s in pulling_simplices(sub)]
    for r in rl: ridges[r]=ridges.get(r,0)+1
    for s in simp:
        M=flint.fmpz_mat([[int(P[i][k])*den-zi[k] for k in range(12)] for i in s])
        vol+=abs(int(M.det())); nsimp+=1
cnt={}
for v in ridges.values(): cnt[v]=cnt.get(v,0)+1
nvol=Fr(vol,den**12)
print('cell',idx,'vertices',m,'facets',len(tight),'sizes',sizes,'ridge multiplicities',cnt,'simplices',nsimp,'own normalised volume',nvol,'time %.0fs'%(time.time()-t0))
for l in open(tmp):
    if 'Volume' in l: print('lrs',l.strip(),'-> normalised',Fr(l.split('=')[1].strip())*479001600)
