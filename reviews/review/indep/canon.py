"""Canonicalise vertex lists to reduced 'D c1..cn' strings (own code).
usage: canon.py lrs FILE.ext OUT   |   canon.py dcn FILE(.xz) OUT"""
import sys, lzma
from fractions import Fraction as F
from math import gcd, lcm
mode, inp, outp = sys.argv[1:4]
op = lzma.open if inp.endswith('.xz') else open
out = open(outp, 'w')
cnt = 0
with op(inp, 'rt') as f:
    for line in f:
        s = line.split()
        if not s or s[0].startswith('#') or s[0].startswith('*'): continue
        if mode == 'lrs':
            if s[0] != '1': continue        # vertices only (lrs rays would start with 0)
            xs = [F(t) for t in s[1:]]
        else:
            try: D = int(s[0])
            except ValueError: continue
            xs = [F(int(t), D) for t in s[1:]]
        den = 1
        for x in xs: den = lcm(den, x.denominator)
        num = [int(x * den) for x in xs]
        out.write(' '.join(map(str, [den] + num)) + '\n'); cnt += 1
print(inp, 'vertices:', cnt)
