#!/usr/bin/env bash
# run_pw.sh - run Quantum ESPRESSO pw.x for an input file

if [ "$#" -ne 1 ]; then
  echo "Usage: $0 <qe_input.in>"
  exit 1
fi

IN="$1"
# Remove .in extension and build output file name
OUT="${IN%.in}.out"
OUT="dft/outputs/$(basename "$OUT")"

# Absolute path to your pw.x executable (edit this if QE path changes)
PWX="/home/narendrarty17/SOURCE/q-e-qe-7.4/bin/pw.x"

# Check if pw.x exists
if [ ! -x "$PWX" ]; then
  echo "ERROR: pw.x not found or not executable at: $PWX"
  echo "Please edit dft/scripts/run_pw.sh to point to the correct path."
  exit 1
fi

echo ">>> Running Quantum ESPRESSO for: $IN"
echo ">>> Output: $OUT"
echo ">>> Executable: $PWX"
echo "-------------------------------------------"

# Run QE and redirect output
"$PWX" -in "$IN" > "$OUT" 2>&1

ec=$?
if [ $ec -eq 0 ]; then
  echo "✅ Done: Wrote $OUT"
else
  echo "❌ pw.x exited with code $ec — check $OUT for errors"
fi
exit $ec