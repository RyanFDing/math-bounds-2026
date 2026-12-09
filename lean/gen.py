#!/usr/bin/env python3
# usage: gen.py records/FILE.txt out.lean  -- writes the data module + theorem for one record
import sys,os,re
src,out=sys.argv[1],sys.argv[2]
t=open(src).read().split(); n,r=int(t[0]),int(t[1]); s=''.join(t[2+r:])
assert len(s)==n
v=lambda ch:int(ch,36)
cols=[v(c) for c in s]; assert max(cols)<r
N=0
for i,c in enumerate(cols): N|=c<<(5*i)
name=re.sub(r'\W','_',os.path.basename(src)[:-4])
open(out,'w').write(f'''import VdW.Basic
/-! Source: prestige-combo/records/{os.path.basename(src)}.
Claim: W({r},3) > {n}: a {r}-colouring of 1..{n} with no monochromatic 3-term AP.
Proof method: kernel `decide` (`decide +kernel`, no native_decide, no extra axioms). -/
namespace VdW.{name}
def n : Nat := {n}
def r : Nat := {r}
/-- packed colours, base-32 digit i = colour of position i (integer i+1) -/
def N : Nat := 0x{N:x}
theorem range_ok : inRange N n r = true := by decide +kernel
theorem diffs_ok : allOk N n r = true := by decide +kernel
/-- the colouring c : Fin {n} → Fin {r} -/
def c : Fin n → Fin r := colouring N n r range_ok
/-- For all a, d with d > 0 and a + 2d < n (0-based positions), no monochromatic 3-AP. -/
theorem no_mono_3AP (a d : Nat) (hd : 0 < d) (h : a + 2 * d < n) :
    ¬ (c ⟨a, by omega⟩ = c ⟨a + d, by omega⟩ ∧ c ⟨a + d, by omega⟩ = c ⟨a + 2 * d, by omega⟩) :=
  VdW.no_mono_3AP N n r range_ok diffs_ok a d hd h
end VdW.{name}
''')
