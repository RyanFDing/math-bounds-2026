# (iv) exact volume identity: sum over all listed centres of normalised volume (12! vol in lattice coordinates) == 12!.
# Simplices: |det| from enum.c (exact Bareiss, __int128).  Deep/shallow: reference cell volume by own triangulation
# (ref_cell_check.py), transported by exact lattice isometries (|det U| = 1) to every cell; cross-check with lrs per cell.
import sys, json, lzma, numpy as np
from fractions import Fraction as Fr
from math import factorial
S=sys.argv[1]; vdeep=int(sys.argv[2]); vshal=int(sys.argv[3])
out=np.loadtxt(S+'/all.out',dtype=np.int64)
assert (out[:,2]==0).all() and (out[:,4]==12).all()
simp=out[476:]; assert (simp[:,3]==13).all()
tot=int(simp[:,5].sum())+252*vdeep+224*vshal
print('simplex volumes histogram',dict(zip(*[x.tolist() for x in np.unique(simp[:,5],return_counts=True)])))
print('sum simplices',int(simp[:,5].sum()),' deep 252 x',vdeep,' shallow 224 x',vshal,' total',tot,' 12! =',factorial(12),' EQUAL' if tot==factorial(12) else ' NOT EQUAL')
for fn in ['isom_deep.json','isom_shallow.json']:
    for j,mp in json.load(open(fn))['maps'].items():
        U=mp['U']; import flint
        assert abs(int(flint.fmpz_mat(U).det()))==1
print('all isometries unimodular')
# lrs cross-check
lv={}
for i in range(476):
    try: s=lzma.open(S+'/lrs/c%d.lrs.xz'%i,'rt').read()
    except FileNotFoundError: continue
    v=[l for l in s.splitlines() if 'Volume=' in l]
    lv[i]=Fr(v[0].split('=')[1].strip())*factorial(12) if v else None
ok_d=[i for i in range(252) if lv.get(i)==vdeep]; ok_s=[i for i in range(252,476) if lv.get(i)==vshal]
print('lrs: cells with output',len(lv),' deep equal',len(ok_d),'/252  shallow equal',len(ok_s),'/224  others',{i:lv[i] for i in lv if (i<252 and lv[i]!=vdeep) or (i>=252 and lv[i]!=vshal)})
