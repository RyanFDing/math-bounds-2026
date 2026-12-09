# Source of this folder

Copied unchanged from branch `cloud-lean` of the private working repo, commit `f222fb181babf46fce370602c157413abf8304e1`, directory `lean/`
(the file `README.md` next to this one is that branch's README, unchanged). This file was added for the public copy.

Not run in the staging copy: no Lean toolchain was installed on the staging machine, so the build was not repeated here. The branch's own record: Lean 4.24.0, `lake build` about 80 s, per-file timings in `timings.txt`, axioms in `axioms.txt` (`propext, Classical.choice, Quot.sound` only).

Two paths in `README.md` and `gen.py` follow the working repo's layout: the colouring files are `../prestige-combo/records/W_*.txt` there and `../vdw/records/W_*.txt` here. To regenerate one data file: `python3 gen.py ../vdw/records/W_15_3_n4091.txt VdW/Data/W_15_3_n4091.lean`.
The five data files embed the colouring as a number, so the Lean build does not read `vdw/` at all.
