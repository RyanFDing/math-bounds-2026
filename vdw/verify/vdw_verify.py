#!/usr/bin/env python3
"""Exact verifier for van der Waerden-type colourings (orchestrator's script).

Input file:
  line 1:  n r k_1 ... k_r
  rest:    the colouring of 1..n as n colour characters ('0'..'9','a'..'z'), whitespace ignored.
Witness for  w(r; k_1,...,k_r) > n  iff for every colour c there is no arithmetic progression
a, a+d, ..., a+(k_c-1)d (d >= 1) inside 1..n whose members all have colour c.
Method: for each colour, bitmask B of its positions; B & B>>d & ... & B>>((k-1)d) must be 0 for all d.
Prints VALID / INVALID; exit code 0 iff VALID.
"""
import sys


def cval(ch):
    if '0' <= ch <= '9':
        return ord(ch) - 48
    if 'a' <= ch <= 'z':
        return ord(ch) - 87
    raise ValueError('bad colour char %r' % ch)


def main():
    toks = open(sys.argv[1]).read().split()
    n, r = int(toks[0]), int(toks[1])
    ks = [int(t) for t in toks[2:2 + r]]
    s = ''.join(toks[2 + r:])
    if len(s) != n:
        print('INVALID: length %d != n %d' % (len(s), n)); sys.exit(1)
    col = [cval(ch) for ch in s]
    if any(c >= r for c in col):
        print('INVALID: colour out of range'); sys.exit(1)
    ok = True
    for c in range(r):
        B = 0
        for i, x in enumerate(col):
            if x == c:
                B |= 1 << i
        k = ks[c]
        d = 1
        while (k - 1) * d <= n - 1:
            X = B
            for j in range(1, k):
                X &= B >> (j * d)
                if not X:
                    break
            if X:
                a = (X & -X).bit_length()  # 1-based start
                print('colour %d: AP of length %d: start %d diff %d' % (c, k, a, d))
                ok = False
                break
            d += 1
        if ok:
            print('colour %d: %d positions, no AP of length %d' % (c, bin(B).count('1'), k))
    if ok:
        print('VALID: witness for w(%d; %s) >= %d' % (r, ','.join(map(str, ks)), n + 1))
        sys.exit(0)
    print('INVALID'); sys.exit(1)


if __name__ == '__main__':
    main()
