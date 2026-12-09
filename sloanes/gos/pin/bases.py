import numpy as np, networkx as nx
U = np.load('U48.npy'); G = U.conj().T@U; S = np.abs(G)**2*36
cls = np.zeros_like(S, dtype=int)
cls[S<0.5]=0; cls[(S>0.5)&(S<3)]=1; cls[(S>3)&(S<6.5)]=6; cls[S>6.5]=7
np.fill_diagonal(cls,-1)
g = nx.Graph([(i,j) for i in range(48) for j in range(i+1,48) if cls[i,j]==0])
comps = [sorted(c) for c in nx.connected_components(g)]
print(len(comps), [len(c) for c in comps])
B = comps
M = np.zeros((8,8),int)
for a in range(8):
  for b in range(8):
    if a!=b: M[a,b] = int(np.median(cls[np.ix_(B[a],B[b])]))
print(M)
np.save('bases.npy', np.array(B))
print("max dev of 6-class from 6:", np.abs(S[cls==6]-6).max(), " 7:", np.abs(S[cls==7]-7).max(), " 1:", np.abs(S[cls==1]-1).max(), " 0:", np.abs(S[cls==0]).max())
