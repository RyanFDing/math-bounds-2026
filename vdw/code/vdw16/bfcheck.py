#!/usr/bin/env python3
# independent O(n^2) brute-force check: every (a,d) with a+2d<n; prints VALID/INVALID, n, r
import sys
t=open(sys.argv[1]).read().split(); n=int(t[0]); r=int(t[1]); s=''.join(t[2+r:])
c=[int(ch,36) for ch in s] if len(s)==n else [int(x) for x in t[2+r:]]
assert len(c)==n, (len(c),n); assert all(0<=x<r for x in c)
bad=[(a,d) for d in range(1,n) for a in range(n-2*d) if c[a]==c[a+d]==c[a+2*d]]
print(('VALID' if not bad else 'INVALID %d e.g. %s'%(len(bad),bad[:3])), 'n',n,'r',r,'colours used',len(set(c)))
