import numpy as np, sys
sys.path.insert(0,'..')
from search import read_file, unit
U = unit(read_file('../records/6x48_0.440958551845.txt',6,48))
G = U.conj().T@U
S = np.abs(G)**2
iu = np.triu_indices(48,1)
v = np.round(S[iu],7)
vals, cnt = np.unique(v, return_counts=True)
for a,c in zip(vals,cnt): print(f"{a:.7f} {c}")
print("7/36=",7/36)
np.save('U48.npy',U)
