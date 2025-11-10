#!/usr/bin/env bash
# run_lammps.sh <lammps_input.in>
if [ "$#" -ne 1 ]; then
  echo "Usage: $0 <lammps_input.in>"
  exit 1
fi
INPUT="$1"
lmp -in "$INPUT" | tee "logs/$(basename ${INPUT}).log"
