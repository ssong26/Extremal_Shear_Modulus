#!/bin/sh
# Floating-point experiments of Section 6.2; not part of the proof. About five minutes.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for f in integrate finite_laminates finite_laminates_and_checks eta_of_construction insertion_test sdp_bound sdp_ext; do
  echo "$f"
  python3 -W ignore experiments/$f.py > outputs/$f.txt
done
