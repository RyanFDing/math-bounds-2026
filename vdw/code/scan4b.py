#!/usr/bin/env python3
# like scan2 but for the (m,q,p,h,a) list, deeper: usage scan4.py r mlo mhi qmin qmax hmin hmax vmax iters restarts nseeds tag [mstep_offset mod]
import sys, subprocess, os
sys.path.insert(0, '/home/user/idea-loop/prestige-combo/vdw3/src')
from scan import check, HERE, ROOT
ROOT=os.path.dirname(os.path.dirname(HERE))+'/focus'
from scan2 import isprime, primroot
r,mlo,mhi,qmin,qmax,hmin,hmax,vmax,iters,restarts,nseeds=map(int,sys.argv[1:12]); tag=sys.argv[12]
cands=[]
for q in range(qmin,qmax+1):
    for p in range(max(5,mlo//q),mhi//q+2):
        m=q*p
        if not (mlo<=m<=mhi) or not isprime(p) or q%p==0: continue
        g=primroot(p)
        for h in range(hmin,hmax+1):
            if (p-1)%h: continue
            gh=pow(g,(p-1)//h,p)
            a=next(x for x in range(1,m,q) if x%p==gh)
            if int(os.environ.get("VMIN","0"))<=q*((p-1)//h+1)<=vmax: cands.append((m,q,p,h,a))
cands.sort(reverse=not os.environ.get("ASC"))
print('ncands',len(cands),flush=True)
for (m,q,p,h,a) in cands:
    for sd in range(1,nseeds+1):
        out=subprocess.run([HERE+'/orbtabu',str(m),str(r),str(sd),str(iters),str(restarts),str(a)],capture_output=True,text=True).stdout
        lines=out.strip().split('\n')
        if 'INFEAS' in lines[0]: break
        print(lines[0][:60],'q',q,'p',p,'h',h,'sd',sd,flush=True)
        if len(lines)>1 and lines[1].startswith('SOL'):
            s=lines[1].split()[1]; ok=check([int(ch,36) for ch in s]*2,r)
            fn=f'{ROOT}/cands/W_{r}_3_n{2*m}_{tag}_m{m}_g{a}.txt'
            if ok: open(fn,'w').write(f"{2*m} {r} "+' '.join(['3']*r)+'\n'+(s+s)+'\n')
            print('FOUND',m,2*m,'check',ok,fn,flush=True); break
