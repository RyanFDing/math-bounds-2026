import json,time,core,numpy as np,math
from fractions import Fraction as F
t=json.load(open('/home/user/idea-loop/prestige-geo/chrom/tried_21609_q24.json'))
tq=[float(F(x)) for x in t['offset_E8_coords']]
B,sub=core.build(1.15,tq,alpha=(3,0))
t0=time.time();H,hn,n=core.Hdata(B);print(len(H),time.time()-t0)
t0=time.time();print(core.layerD(B,sub,H,hn),time.time()-t0)
t0=time.time();r2,x,v=core.Rest(H,hn,60);print(r2,time.time()-t0, t['R2_L10_lower'])
