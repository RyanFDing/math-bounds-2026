#!/usr/bin/env python3
"""Rebuild records/W_16_3_n3238.txt from the Roldan-Raggi-Garibay witness (mraggi/sidon-ramsey-verification @ 6f26072,
vdw/certificates.json, copied to sources/vdw/raggi/certificates.json): prepend one integer of colour 'i' to their
16-colouring of 1..3237.  Run from prestige-combo/:  python3 records/make_W_16_3.py && python3 verify/vdw_verify.py records/W_16_3_n3238.txt
"""
import json
A = '0123456789abcdefghijklmnopqrstuvwxyz'
c = json.load(open('sources/vdw/raggi/certificates.json'))['best']['16']['coloring']
s = 'i' + c
t = ''.join(A[ord(ch) - 97] for ch in s)
open('records/W_16_3_n3238.txt', 'w').write('%d 16 %s\n%s\n' % (len(t), ' '.join(['3'] * 16), t))
print(len(t))
