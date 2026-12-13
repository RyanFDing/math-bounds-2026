#!/usr/bin/env python3
# drop k points from the front (side=f) or back (side=b) of a colouring file. usage: trunc.py IN k side OUT
import sys
t=open(sys.argv[1]).read().split(); n,r=int(t[0]),int(t[1]); s=''.join(t[2+r:]); k=int(sys.argv[2])
s=s[k:] if sys.argv[3]=='f' else s[:len(s)-k]
open(sys.argv[4],'w').write(f"{len(s)} {r} "+' '.join(['3']*r)+'\n'+s+'\n')
