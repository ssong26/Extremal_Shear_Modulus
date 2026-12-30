#!/bin/sh
# Exact computations: the proof, and the identities behind Remark 4.4. Less than a minute.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for f in verify_lower verify_upper verify_comment_bound; do
  python3 checks/$f.py > outputs/$f.txt
  if grep -q FAIL outputs/$f.txt; then cat outputs/$f.txt; exit 1; fi
  grep '^ALL PASS' outputs/$f.txt
done
