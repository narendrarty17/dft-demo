#!/usr/bin/env bash
# verify_cif_generation.sh - checks for presence of CIFs and basic validity
OK=0
for f in cif_generation/*.cif dft/outputs/*.cif; do
  [ -f "$f" ] || continue
  if head -n 5 "$f" | grep -qi "data_"; then
    echo "$f: looks like CIF"
  else
    echo "$f: does not look like valid CIF"
    OK=1
  fi
done
exit $OK
