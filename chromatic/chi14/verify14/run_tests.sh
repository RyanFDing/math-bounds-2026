#!/bin/bash
# Run every tampered case in tests/ (or those given as arguments); each must end with OVERALL: FAIL.
# K12 cases use --vol own (own triangulation + verified affine bijections) to save time; see REPORT.md.
cd "$(dirname "$0")"
mkdir -p logs/tests
cases="$@"; [ -z "$cases" ] && cases=$(ls tests)
for c in $cases; do
  chk=$(grep '^checks=' tests/$c/TEST.txt | cut -d= -f2)
  exp=$(grep '^expect=' tests/$c/TEST.txt | cut -d= -f2-)
  timeout 7200 python3 verify14.py tests/$c/claim14.json --checks "$chk" --vol own > logs/tests/$c.log 2>&1
  rc=$?
  ov=$(grep '^OVERALL' logs/tests/$c.log)
  fl=$(grep -E ' FAIL ' logs/tests/$c.log | sed -E 's/^\[ *[0-9.]+s\] //' | cut -c1-60 | sed 's/ *$//' | paste -sd ';' -)
  echo "$c | checks $chk | rc $rc | $ov | expected: $exp | failed: $fl"
done
