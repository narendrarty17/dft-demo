#!/usr/bin/env bash
#
# run_all_qe_ase.sh
#
# Runs Quantum ESPRESSO pw.x for all inputs in dft/inputs/*.in
# For each .in:
#  - runs the job (via run_pw.sh)
#  - checks quick convergence message
#  - calls parse_qe_output_ase.py to extract final coords & energy and write CIF
#  - prints an essential summary to terminal
#  - appends a CSV line to logs/qe_run_summary.csv
#
# Usage: ./dft/scripts/run_all_qe_ase.sh
#
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
INPUT_DIR="${ROOT}/inputs"
OUTPUT_DIR="${ROOT}/outputs"
LOGDIR="$(cd "${ROOT}/.." && pwd)/logs"
PARSER="${ROOT}/scripts/parse_qe_output_ase.py"
RUNPW="${ROOT}/scripts/run_pw.sh"
SUMMARY_CSV="${LOGDIR}/qe_run_summary.csv"

mkdir -p "${OUTPUT_DIR}" "${LOGDIR}"

# create header for summary csv if not present
if [ ! -f "${SUMMARY_CSV}" ]; then
  echo "basename,exit_code,converged,total_energy_Ry,total_energy_eV,cif_path,out_file" > "${SUMMARY_CSV}"
fi

# iterate
for inpath in "${INPUT_DIR}"/*.in; do
  [ -f "${inpath}" ] || continue
  base=$(basename "${inpath}" .in)
  outpath="${OUTPUT_DIR}/${base}.out"
  cifpath="${OUTPUT_DIR}/${base}_relaxed.cif"

  echo "========================"
  echo "JOB: ${base}"
  echo "INPUT: ${inpath}"
  echo "OUTPUT: ${outpath}"
  echo "CIF (target): ${cifpath}"
  echo "------------------------"

  # Skip if already have CIF and it looks valid (simple existence check)
  if [ -f "${cifpath}" ]; then
    echo "SKIP: ${base} -> relaxed CIF already exists: ${cifpath}"
    # still attempt to detect convergence from output if present
    conv_flag="UNKNOWN"
    if [ -f "${outpath}" ] && grep -q "convergence has been achieved" "${outpath}"; then
      conv_flag="YES"
    elif [ -f "${outpath}" ]; then
      conv_flag="NO"
    fi
    echo "  convergence: ${conv_flag}"
    echo "  (to re-run, remove ${cifpath} or the output file)"
    echo "========================"
    # append a CSV line with minimal data (no energy)
    echo "${base},SKIP,${conv_flag},, ,${cifpath},${outpath}" >> "${SUMMARY_CSV}"
    continue
  fi

  # run the job (run_pw.sh will place output in dft/outputs/<name>.out)
  echo "Running pw.x for ${base} ..."
  if "${RUNPW}" "${inpath}"; then
    run_ec=0
  else
    run_ec=$?
  fi

  # now check convergence from output
  conv="NO"
  if [ -f "${outpath}" ] && grep -q "convergence has been achieved" "${outpath}"; then
    conv="YES"
  fi

  # call parser to extract final structure + energy and write CIF
  if [ -f "${outpath}" ]; then
    python3 "${PARSER}" "${outpath}" "${OUTPUT_DIR}/${base}" || {
      echo "Parser failed for ${outpath}. See output above."
      # still write a CSV line indicating failure
      echo "${base},${run_ec},${conv},,,${cifpath},${outpath}" >> "${SUMMARY_CSV}"
      continue
    }
    # if parser succeeded, it prints "OK: wrote CIF -> ..." line and exits 0
  else
    echo "ERROR: output file not found: ${outpath}"
    echo "${base},NO_OUT,${conv},,,${cifpath},${outpath}" >> "${SUMMARY_CSV}"
    continue
  fi

  # re-check energy from generated CIF? not necessary, parser printed energy.
  # For CSV, we will extract the energy by re-parsing the output (simple grep)
  total_energy_Ry=$(grep -i "^\s*!.*total energy" -m1 -n "${outpath}" | tail -n +1 | sed -n '1p' 2>/dev/null || true)
  # Try a robust extraction (the parser already printed energy; we'll do a small search)
  ry_val=$(grep -E '^\s*!.*total energy' "${outpath}" 2>/dev/null | tail -n 1 | awk -F'=' '{print $2}' | awk '{print $1}' || true)
  if [ -n "${ry_val}" ]; then
    # compute eV using bc or python
    ev_val=$(python3 - <<PY
ry = float(${ry_val})
print(ry * 13.605693009)
PY
)
    echo "${base},${run_ec},${conv},${ry_val},${ev_val},${cifpath},${outpath}" >> "${SUMMARY_CSV}"
    echo "RESULT: converged=${conv}   energy=${ry_val} Ry (${ev_val} eV)   cif=${cifpath}"
  else
    # fallback: try to find any "total energy" numeric
    any_val=$(grep -i "total energy" "${outpath}" | tail -n1 | awk '{for(i=1;i<=NF;i++){ if ($i ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) { print $i; break }}}')
    echo "${base},${run_ec},${conv},${any_val},,${cifpath},${outpath}" >> "${SUMMARY_CSV}"
    echo "RESULT: converged=${conv}   energy=${any_val} (unit unknown)   cif=${cifpath}"
  fi

  echo "========================"
done

echo "BATCH DONE. Summary saved to ${SUMMARY_CSV}"