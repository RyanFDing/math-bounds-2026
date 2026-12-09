# Delsarte LP bound for line packings in CP^{d-1}: max N with all |<x,y>|^2 <= a
import numpy as np, sys
from scipy.special import eval_jacobi
from scipy.optimize import linprog
d=int(sys.argv[1]); a=float(sys.argv[2]); K=int(sys.argv[3])
def Q(k,t): return eval_jacobi(k,d-2,0,2*t-1)/eval_jacobi(k,d-2,0,1.0)
ts=np.linspace(0,a,4000)
# f = 1 + sum_{k>=1} c_k Q_k, c_k>=0, f(t)<=0 on [0,a]; minimize f(1)=1+sum c_k
A=np.array([[Q(k,t) for k in range(1,K+1)] for t in ts]); b=-np.ones(len(ts))
r=linprog(np.ones(K),A_ub=A,b_ub=b,bounds=[(0,None)]*K,method='highs')
print(d,a,K,r.status, 1+r.fun if r.status==0 else None, np.round(r.x,5) if r.status==0 else None)
