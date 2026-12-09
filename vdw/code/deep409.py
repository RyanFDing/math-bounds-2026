#!/usr/bin/env python3
# deep seed sweep on N = q*p, colour-fixing subgroup of order h of Z_p^* lifted with a = 1 mod q (the family of the W(17,3) record,
# p = 409). usage: deep409.py r p qlist hlist iters restarts seed_lo seed_hi tag
import sys, subprocess, os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+'/../vdw3/src')
from scan import check
from scan2 import primroot
r,p=int(sys.argv[1]),int(sys.argv[2]); qs=[int(x) for x in sys.argv[3].split(',')]; hs=[int(x) for x in sys.argv[4].split(',')]
iters,restarts,s0,s1=map(int,sys.argv[5:9]); tag=sys.argv[9]
g=primroot(p)
for sd in range(s0,s1+1):
    for q in qs:
        for h in hs:
            N=q*p; w=pow(g,(p-1)//h,p); QB=int(os.environ.get('QB','1')); a=next(x for x in range(QB%q,N,q) if x%p==w and x>0)
            out=subprocess.run([HERE+'/shifttabu',str(N),str(r),str(sd),str(iters),str(restarts),f'{a}:0'],capture_output=True,text=True).stdout
            lines=out.strip().split('\n'); print(lines[0][:90],'q',q,'h',h,'sd',sd,flush=True)
            if len(lines)>1 and lines[1].startswith('SOL'):
                sol=lines[1].split()[1]; ok=check([int(ch,36) for ch in sol]*2,r)
                fn=f'{HERE}/cands/W_{r}_3_n{2*N}_{tag}_N{N}_a{a}.txt'
                if ok: open(fn,'w').write(f"{2*N} {r} "+' '.join(['3']*r)+'\n'+(sol+sol)+'\n')
                print('FOUND',N,2*N,'check',ok,fn,flush=True)
