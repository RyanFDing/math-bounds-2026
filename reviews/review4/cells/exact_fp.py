# Independent exact (Fraction-only) Fincke-Pohst: for centre z = a/den find all K12 points p with |p - z|^2 <= r2.
# Used to cross-check the C enumerator (which uses doubles + slack) on all deep/shallow centres and a random sample of simplices.
import sys, json, random
from fractions import Fraction as F
from math import isqrt, floor, ceil
G=[[int(x) for x in r] for r in json.load(open('../../r12/records/chi14/k12_holes.json'))['gram']]
n=12
# exact LDL: Q(y) = sum_i d_i (y_i + sum_{j>i} m_ij y_j)^2
A=[[F(x) for x in r] for r in G]; d=[None]*n; m=[[F(0)]*n for _ in range(n)]
for i in range(n):
    d[i]=A[i][i]-sum(d[k]*m[k][i]**2 for k in range(i))
    for j in range(i+1,n): m[i][j]=(A[i][j]-sum(d[k]*m[k][i]*m[k][j] for k in range(i)))/d[i]
assert all(x>0 for x in d)
def fl_sqrt_bounds(c, B, dd):
    # integers x with dd*(x-c)^2 <= B  <=> |x - c| <= sqrt(B/dd); exact via isqrt on scaled rationals
    s=B/dd
    if s<0: return 1,0
    # lo = ceil(c - sqrt(s)), hi = floor(c + sqrt(s)), computed conservatively then filtered exactly
    num,den=s.numerator,s.denominator
    r=isqrt(num*den)//den  # floor(sqrt(s)) roughly (<= sqrt(s))
    r+=2
    lo=ceil(c-r); hi=floor(c+r)
    return lo,hi
def enum(z, r2):
    res=[]; x=[0]*n
    def rec(k, B):
        c=z[k]-sum(m[k][j]*(x[j]-z[j]) for j in range(k+1,n))
        lo,hi=fl_sqrt_bounds(c,B,d[k])
        for v in range(lo,hi+1):
            t=d[k]*(v-c)**2
            if t>B: continue
            x[k]=v
            if k==0: res.append((tuple(x), r2-(B-t)))   # exact |p-z|^2 = r2 - remaining budget
            else: rec(k-1,B-t)
    rec(n-1, F(r2))
    return res
if __name__=='__main__':
    S=sys.argv[1]; nsample=int(sys.argv[2])
    L=[l.split() for l in open(S+'/centres.txt')]
    r2s={0:F(8,3),1:F(2),2:F(56,27),3:F(52,25)}
    random.seed(4)
    idxs=list(range(476))+random.sample(range(476,len(L)),nsample)
    bad=0; tally={}
    for i in idxs:
        t=int(L[i][0]); den=int(L[i][1]); z=[F(int(a),den) for a in L[i][3:]]
        pts=enum(z,r2s[t])
        inside=[p for p,dist in pts if dist<r2s[t]]
        on=[p for p,dist in pts if dist==r2s[t]]
        if inside: bad+=1
        key=(t,len(inside),len(on)); tally[key]=tally.get(key,0)+1
    print('checked',len(idxs),'bad',bad,'tally (type,#inside,#on):',tally)
