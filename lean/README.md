# Lean 4 certificates: van der Waerden colourings have no monochromatic 3-AP

Machine-checked (Lean 4.24.0, core only, no Mathlib) proofs that the colourings in `prestige-combo/records/` contain no
monochromatic 3-term arithmetic progression, i.e. W(r,3) > n in the convention of arXiv 2611.41715 (a colouring of
[1..n] with r colours and no monochromatic a, a+d, a+2d, d >= 1).

| file | claim | proof method | trust | build time (1 core, one file) |
|---|---|---|---|---|
| VdW/Data/W_11_3_n1217.lean | W(11,3) > 1217 | `decide +kernel` | Lean kernel only | 4.5 s |
| VdW/Data/W_14_3_n2717.lean | W(14,3) > 2717 | `decide +kernel` | Lean kernel only | 12.2 s |
| VdW/Data/W_15_3_n4091.lean | W(15,3) > 4091 | `decide +kernel` | Lean kernel only | 19.7 s |
| VdW/Data/W_16_3_n4113.lean | W(16,3) > 4113 | `decide +kernel` | Lean kernel only | 21.4 s |
| VdW/Data/W_17_3_n4222.lean | W(17,3) > 4222 | `decide +kernel` | Lean kernel only | 22.9 s |

No `native_decide`, no `sorry`, no added axioms: `lake env lean Axioms.lean` prints only `propext, Classical.choice, Quot.sound`
for every theorem (`axioms.txt`). The W(23,3)/W(24,3) product files are not in `prestige-combo/records/`, so they were not done.

## Build
```
# Lean 4.24.0 (toolchain file lean-toolchain); elan's host was blocked in the cloud box, so the release tarball was used:
#   https://github.com/leanprover/lean4/releases/download/v4.24.0/lean-4.24.0-linux.tar.zst
cd lean && lake build            # about 80 s total
python3 gen.py ../prestige-combo/records/W_15_3_n4091.txt VdW/Data/W_15_3_n4091.lean   # regenerate one data file
```

## What is stated (read `VdW/Data/*.lean`, last theorem)
`c : Fin n -> Fin r` and, for all a d : Nat with 0 < d and a + 2d < n,
`not (c a = c (a+d) /\ c (a+d) = c (a+2d))`. Positions are 0-based (position i is the integer i+1); the property is
translation invariant, so this equals the 1..n statement. The colouring is the txt file's second line, packed as one
natural number (hex literal `N`, base-32 digit i = colour of position i, chars 0-9a-v as in the txt files); `c i` is digit i
(`range_ok` proves every digit < r). Off-by-one check: `prestige-combo/verify/vdw_verify.py` reports VALID for the
same five files (`w(r;3..3) >= n+1`), and a deliberately corrupted n=1217 file (positions 0-2 equal) is INVALID there and
fails to build in Lean.

## Why the proof is not a naive loop
A direct triple loop made the kernel run out of memory (it caches every shifted big number). `VdW/Basic.lean` instead
builds, per colour k, the bitmask of its positions and checks `B &&& (B >>> d) &&& (B >>> 2d) = 0` for all d (as the
Python checker does), and proves once (`allOk_spec`, via `maskGo_bit`) that this implies the pointwise statement.
`decide +kernel` evaluates that checker in the kernel (GMP-accelerated Nat ops), so the checker is not trusted, only the kernel.
