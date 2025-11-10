#!/usr/bin/env bash
# check_qe_convergence.sh - simple grep for 'convergence has been achieved'
OUTDIR="../dft/outputs"
for f in "$OUTDIR"/*.out; do
  if grep -q "convergence has been achieved" "$f"; then
    echo "$f: converged"
  else
    echo "$f: NOT converged (check file)"
  fi
done
