#!/bin/sh
# Re-run the checks reported in the Supplementary Methods.
# Run from this folder:  cd checks && sh run_all.sh
# margin_selection.py takes about 15 minutes.
PY="${PY:-python}"
for s in heldout_fitting margin_selection bootstrap_threshold; do
  echo "== $s"
  $PY $s.py > outputs/$s.txt 2>&1
done
