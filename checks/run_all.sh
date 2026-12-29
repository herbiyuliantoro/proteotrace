#!/bin/sh
# Re-run the checks reported in the Supplementary Methods.
# Run from this folder:  cd checks && sh run_all.sh
PY="${PY:-python}"
for s in heldout_fitting bootstrap_threshold; do
  echo "== $s"
  $PY $s.py > outputs/$s.txt 2>&1
done
