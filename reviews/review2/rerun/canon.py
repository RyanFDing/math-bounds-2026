import sys
from math import gcd
mode=sys.argv[1]  # canon | neg
for line in sys.stdin:
    v=[int(x) for x in line.split()]
    D,c=v[0],v[1:]
    if mode=='neg': c=[-x for x in c]
    if D<0: D=-D; c=[-x for x in c]
    g=D
    for x in c: g=gcd(g,x)
    print(D//g,*[x//g for x in c])
