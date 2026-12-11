# Extract the exact vertex sets P_z (from the C enumerator's binary output) for deep/shallow cells; write lrs V-rep files.
import numpy as np, sys
S = sys.argv[1]
out = np.loadtxt(S + '/all.out', dtype=np.int64)
pts = np.fromfile(S + '/all.bin', dtype=np.int8).reshape(-1, 12)
off = np.concatenate([[0], np.cumsum(out[:, 3])])
assert off[-1] == len(pts)
np.save(S + '/offsets.npy', off)
for idx in [0, 252]:
    P = pts[off[idx]:off[idx + 1]].astype(int)
    with open(S + '/cell%d.ext' % idx, 'w') as f:
        f.write('cell%d\nV-representation\nbegin\n%d 13 integer\n' % (idx, len(P)))
        for p in P: f.write('1 ' + ' '.join(map(str, p)) + '\n')
        f.write('end\nvolume\n')
    print(idx, len(P))
