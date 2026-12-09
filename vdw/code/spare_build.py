# build the periodic extension: base cyclic r0-colouring of Z_N (first N chars of a doubled record), spare colours r0..r0+s-1 on "x e j" positions x+e*N
import sys
base,spare,s,out=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4]
t=open(base).read().split(); r0=int(t[1]); col=''.join(t[2+r0:]); N=int(t[0])//2; assert col[:N]==col[N:2*N]
rows=[tuple(map(int,l.split())) for l in open(spare) if l.strip()]; T=len(rows); L=2*N+T; r=r0+s
D='0123456789abcdefghijklmnopqrstuvwxyz'
c=[col[p%N] for p in range(L)]
for (x,e,j) in rows: c[x+e*N]=D[r0+j]
open(out,'w').write(f"{L} {r} "+' '.join(['3']*r)+'\n'+''.join(c)+'\n'); print(out,L,r)
