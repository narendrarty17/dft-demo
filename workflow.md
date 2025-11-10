# Workflow (DFT → CIF → MD)

See the 'cif_generation', 'dft', and 'md' folders for detailed steps.

High-level:
1. prepare structures (cif_generation/notebooks/01_prepare_structures.ipynb)
2. run DFT relaxations (dft/scripts/run_pw.sh) using QE input templates (cif_generation/templates/)
3. verify DFT convergence (dft/scripts/check_qe_convergence.sh)
4. export relaxed structures to CIF (cif_generation/scripts/export_to_cif.py)
5. convert CIF to MD data (md/scripts/convert_to_lammps.py)
6. run MD (md/scripts/run_lammps.sh)
7. collect logs in logs/ and per-step verification docs in each folder (see docs/)
