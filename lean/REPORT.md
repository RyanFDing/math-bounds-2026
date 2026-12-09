# Lean 12-07
Run lean (Sonnet lead, no subagents, no Fable). Result: all five required records are machine-checked in Lean 4.24.0
(core only, no Mathlib): W(11,3)>1217, W(14,3)>2717, W(15,3)>4091, W(16,3)>4113, W(17,3)>4222, each by `decide +kernel`
(kernel-checked, no `native_decide`, axioms only propext/Classical.choice/Quot.sound). Builds with `lake build` (~80 s total);
per-file timings and trust in `README.md`. See `README.md` for the exact statement and the off-by-one check.

Done differently / skipped:
- Lean installed from the GitHub release tarball (elan's release.lean-lang.org was refused by the proxy; `elan` itself installed but could not fetch a toolchain). Needed `pip install zstandard` to unpack the .tar.zst (no zstd binary).
- Mathlib not used (core only).
- W(23,3)/W(24,3) product files skipped: they are not in `prestige-combo/records/`.
- A first naive version (triple loop over a,d with `Nat.all`) was killed by the kernel OOM; replaced by the bitmask checker.
- No subagents used.
Commands run: git fetch/checkout -b cloud-lean origin/cloud-prestige-combo; sh elan-init.sh -y --default-toolchain none; curl release tarball; python unzstd; `lake build`, `lake env lean Axioms.lean`, `python3 prestige-combo/verify/vdw_verify.py` on the five files, `python3 gen.py` per record, a corrupted-file negative test.
