# review3: parse lrs/mplrs V-representation output into exact integer arrays K = [D, C_1..C_10] (point C/D in lowest terms, D>0).
# Usage: parse.py in.ext out.npy [nproc]
import sys, numpy as np
from math import gcd
from fractions import Fraction as F
from multiprocessing import Pool
n = 10
def conv(lines):
    out = []; big = []
    for line in lines:
        t = line.split()
        if len(t) != n+1 or t[0] != '1': continue
        nums = []; dens = []
        for s in t[1:]:
            if '/' in s: p, q = s.split('/'); nums.append(int(p)); dens.append(int(q))
            else: nums.append(int(s)); dens.append(1)
        D = 1
        for q in dens: D = D*q//gcd(D, q)
        C = [p*(D//q) for p, q in zip(nums, dens)]
        g = D
        for x in C: g = gcd(g, x)
        row = [D//g] + [x//g for x in C]
        if max(abs(x) for x in row) >= 2**62: big.append(line)
        else: out.append(row)
    return out, big
def chunks(path, size=200000):
    buf = []
    with open(path) as f:
        for line in f:
            if line.startswith(' 1 ') or line.startswith('1 '):
                buf.append(line)
                if len(buf) >= size: yield buf; buf = []
            elif (line.startswith(' 0 ') or line.startswith('0 ')) and len(line.split()) == n+1:
                print('RAY LINE:', line.strip()[:100]); raise SystemExit(2)
    if buf: yield buf
if __name__ == '__main__':
    inp, outp = sys.argv[1], sys.argv[2]; npr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    rows = []; bigs = []
    with Pool(npr) as pool:
        for o, b in pool.imap(conv, chunks(inp)): rows.extend(o); bigs.extend(b)
    K = np.array(rows, dtype=np.int64).reshape(-1, n+1)
    np.save(outp, K); print('points', len(K), 'too_big', len(bigs), 'maxD', int(K[:, 0].max()) if len(K) else 0, 'max|C|', int(np.abs(K[:, 1:]).max()) if len(K) else 0)
