#!/usr/bin/env bash
# Runs every LIGHT check in this repository and prints PASS / FAIL / SKIP per item. Exit code 1 if any FAIL.
# Needs: python3 with numpy, mpmath, sympy. Optional: python-flint (chi(R^10)<=21609 separation check), lake (Lean build).
# PY=/path/to/python overrides the interpreter. Checks that are too heavy for a laptop are listed under SKIP with their command.
cd "$(dirname "$0")" || exit 2
ROOT=$PWD; PY=${PY:-python3}; TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
NP=0; NF=0; NS=0
res() { # status name detail
  printf '%-5s %s%s\n' "$1" "$2" "${3:+  ($3)}"
  case $1 in PASS) NP=$((NP+1));; FAIL) NF=$((NF+1));; *) NS=$((NS+1));; esac; }

# ---- 1. van der Waerden: three independent checkers per colouring
for f in vdw/records/W_11_3_n1217 vdw/records/W_14_3_n2717 vdw/records/W_15_3_n4091 vdw/records/W_16_3_n4113 \
         vdw/records/W_17_3_n4222 vdw/products/W_23_3_n12273_prod15 vdw/products/W_24_3_n12339_prod16 \
         vdw/records/W_16_3_n4156 vdw/records/W_17_3_n4282 vdw/records/W_23_3_n12291 vdw/products/W_24_3_n12468_prod16; do
  t=$(basename "$f"); ok=1
  $PY -I vdw/verify/vdw_verify.py "$f.txt" 2>&1 | grep -q '^VALID' || ok=0
  $PY -I vdw/verify/vdw_verify_indep.py "$f.txt" 2>&1 | grep -q '^VALID' || ok=0
  $PY -I vdw/verify/vdw_check.py "$f.txt" 2>&1 | grep -q 'A=PASS.*B=PASS' || ok=0
  [ $ok = 1 ] && res PASS "vdW $t" "3 checkers" || res FAIL "vdW $t"
done
# sanity: the previous-best witnesses are themselves valid colourings (so the comparison is like for like)
ok=1; for f in vdw/previous/*.txt; do $PY -I vdw/verify/vdw_verify.py "$f" 2>&1 | grep -q '^VALID' || ok=0; done
[ $ok = 1 ] && res PASS "vdW previous-best witnesses are valid" "vdw/previous/" || res FAIL "vdW previous-best witnesses"
# negative control: a deliberately bad colouring must be rejected
$PY -I vdw/verify/vdw_verify.py vdw/verify/tests/vdw_2_3_9_bad.txt >/dev/null 2>&1 && res FAIL "vdW negative control (bad file accepted)" || res PASS "vdW negative control (bad file rejected)"

# ---- 2. Lean 4 (core only, ~80 s)
if command -v lake >/dev/null 2>&1; then
  (cd lean && lake build >"$TMP/lean.log" 2>&1) && res PASS "Lean build, 5 theorems by decide +kernel" "lake build" || { res FAIL "Lean build"; tail -5 "$TMP/lean.log"; }
else res SKIP "Lean build" "lake not installed; see lean/README.md (Lean 4.24.0, run: cd lean && lake build)"; fi

# ---- 3. Sloanes
$PY -I sloanes/gos/indep/gauss48.py sloanes/records/gos/6x48_gauss_exact.txt >"$TMP/g.log" 2>&1
grep -q 'CLAIM VERIFIED' "$TMP/g.log" && grep -q 'FILE AGREES' "$TMP/g.log" \
  && res PASS "Sloanes 6x48 coherence = sqrt(7)/6 exactly (Z[zeta_42] arithmetic)" || res FAIL "Sloanes 6x48 exact construction"
$PY -I sloanes/gos/indep/exactcheck.py sloanes/records/gos sloanes/gos/sotafiles "$TMP/ec.json" >"$TMP/ec.log" 2>&1
n=$(grep -c 'cert=True .*fullrank=True nopar=True' "$TMP/ec.log"); m=$(grep -c . "$TMP/ec.log")
[ "$n" = 18 ] && [ "$m" = 18 ] && res PASS "Sloanes 18 packings beat previous best (exact rational test, margin >= 1e-8, full rank, no parallel pair)" || res FAIL "Sloanes exactcheck" "$n of $m lines ok"
v=$($PY -I -W ignore sloanes/gos/score.py 6 48 sloanes/records/gos/6x48_0.440958551845.txt 2>/dev/null | cut -d' ' -f1)
[ "$v" = 0.440958551844578 ] && res PASS "Sloanes 6x48 mpmath scorer" "$v" || res FAIL "Sloanes 6x48 mpmath scorer" "$v"

# ---- 4. chi(R^10) <= 28812: independent verifier (about 20 s, 1.0M-vertex list read from the .xz)
mkdir -p "$TMP/prestige-geo"; cp -R "$ROOT/chromatic/chrom" "$TMP/prestige-geo/chrom"  # copy: the script rewrites its own verify2/REPORT.md
# the script hard-codes its original data path; point it at the temp copy
sed "s|/home/user/idea-loop/prestige-geo/chrom|$TMP/prestige-geo/chrom|" chromatic/chrom/verify2/verify_all.py >"$TMP/va.py"
(cd "$TMP" && $PY -I va.py >"$TMP/va.log" 2>&1)
grep -q 'allok True' "$TMP/va.log" && res PASS "chi(R^10) <= 28812: checks A-D (lattice, strip lemma, 1,031,456 vertices, 165 certificates)" \
  "check E (PPL comparison) never ran and is superseded by adjacency closure + lrs, see reviews/" || res FAIL "chi(R^10) <= 28812 verifier"

# ---- 4b. chi(R^11) <= 115248 (checked by AI agents, no human review yet): exact checker verify3 (needs gmpy2, python-flint; ~2 s)
if (cd chromatic && $PY -I chrom/verify3/verify_claim11.py chrom/d11/claim_115248.json 2>&1 | grep -q '^OVERALL: PASS'); then
  res PASS "chi(R^11) <= 115248 (AI-reviewed, no human review yet; relies on the 28812 covering-radius certificate)" ""
else res FAIL "chi(R^11) <= 115248" ""; fi

# ---- 5. chi(R^10) <= 21609: dual certificates (needs python-flint), independent code from review2
if $PY -c 'import flint' 2>/dev/null; then
  cp reviews/review2/codecheck/sep_check.py "$TMP/sep_check.py"   # reads prestige-geo/chrom/ in the temp copy made above
  (cd "$TMP" && $PY -I sep_check.py >"$TMP/sc.log" 2>&1)
  grep -q 'RESULT: ALL PASS' "$TMP/sc.log" && res PASS "chi(R^10) <= 21609: separation (189 exact dual certificates) + U, Lw, cutoff arithmetic" || res FAIL "chi(R^10) <= 21609 separation check"
else res SKIP "chi(R^10) <= 21609 separation check" "needs python-flint: pip install python-flint"; fi
res SKIP "chi(R^10) <= 21609 vertex list (12,210,822 vertices, 1 GB, not in repo)" "see chromatic/README.md for the commands"
# ---- 6. Covering designs: every t-subset covered, block size, distinct blocks, size matches file name
for f in coverings/records/C_*.txt; do
  set -- $(basename "$f" .txt | tr '_b' '  ')
  r=$($PY -I coverings/verify_cover.py "$f" "$2" "$3" "$4" "$5" 2>&1)
  case $r in VALID*) res PASS "Cover C($2,$3,$4) = $5";; *) res FAIL "Cover C($2,$3,$4)" "$r";; esac
done
$PY -I coverings/verify_cover.py coverings/tests/C_40_12_3_missing_block.txt 40 12 3 >/dev/null 2>&1 && res FAIL "Cover negative control (bad file accepted)" || res PASS "Cover negative control (bad file rejected)"

echo; echo "PASS=$NP FAIL=$NF SKIP=$NS"; [ $NF = 0 ]
