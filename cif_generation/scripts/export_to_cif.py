#!/usr/bin/env python3
# export_to_cif.py
# Reads a relaxed structure (e.g. from pw.x output or an .xyz) and writes a CIF.
# Prefer using pymatgen or ASE. Example (ASE):
"""
from ase.io import read, write
atoms = read('dft/outputs/mgh2_relaxed.xyz')  # change path as needed
write('dft/outputs/mgh2_relaxed.cif', atoms)
"""
print("Use ASE/pymatgen to export to CIF. See README for exact commands.")
