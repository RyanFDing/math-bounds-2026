# Float-free re-check of ALL centres (chunk lo..hi): exact Fraction Fincke-Pohst (exact_fp.enum); compare the vertex set P_z
# with the C enumerator's output point-for-point; require no point strictly inside.
import sys, numpy as np
from fractions import Fraction as F
from exact_fp import enum
S=sys.argv[1]; lo=int(sys.argv[2]); hi=int(sys.argv[3])
off=np.load(S+'/offsets.npy'); pts=np.fromfile(S+'/all.bin',dtype=np.int8).reshape(-1,12)
L=open(S+'/centres.txt').readlines()
r2s={0:F(8,3),1:F(2),2:F(56,27),3:F(52,25)}
bad=0; n=0
for i in range(lo,min(hi,len(L))):
    t=L[i].split(); ty=int(t[0]); den=int(t[1]); z=[F(int(a),den) for a in t[3:]]
    res=enum(z,r2s[ty])
    inside=[p for p,d in res if d<r2s[ty]]; on=sorted(p for p,d in res if d==r2s[ty])
    C=sorted(tuple(int(x) for x in r) for r in pts[off[i]:off[i+1]])
    if inside or on!=C: bad+=1; print('MISMATCH',i,len(inside),len(on),len(C),flush=True)
    n+=1
print('chunk',lo,hi,'checked',n,'bad',bad,flush=True)
