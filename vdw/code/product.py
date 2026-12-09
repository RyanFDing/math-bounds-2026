# Z_3 palette product (Blankenship-Cummings-Taranchuk p=3): r colours, base s-colouring of [n] with 3s <= 2r
# x-1 = 3q+j (q in [0,n), j in 0..2) gets colour (j*s + base(q)) mod r. No colour in all 3 residue classes,
# so APs with 3 !| d are not mono; APs with 3 | d stay in one class and are APs of the base.
import sys
base,r,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]
t=open(base).read().split(); n,s=int(t[0]),int(t[1]); col=[int(ch,36) for ch in ''.join(t[2+s:])]
assert len(col)==n and 3*s<=2*r
dig='0123456789abcdefghijklmnopqrstuvwxyz'
res=''.join(dig[(j*s+col[q])%r] for q in range(n) for j in range(3))
open(out,'w').write(f"{3*n} {r} "+' '.join(['3']*r)+'\n'+res+'\n'); print(out,3*n)
