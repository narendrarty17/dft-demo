#!/usr/bin/env python3
"""
parse_qe_output_ase.py

Parse Quantum ESPRESSO pw.x output (.out) and:
 - extract the last reported 'ATOMIC_POSITIONS' block (in angstroms or crystal)
 - extract the last reported total energy
 - construct an ASE Atoms object and write a CIF file

Usage:
  python3 parse_qe_output_ase.py <qe_output.out> <out_prefix_no_ext>

Outputs:
  - <out_prefix_no_ext>_relaxed.cif   (ASE-written CIF)
  - prints status and key values to stdout (energy, atom count)
Notes:
 - This parser is intentionally conservative and robust for common pw.x text outputs.
 - It looks for the *last* occurrence of a block starting with "ATOMIC_POSITIONS"
   and then reads subsequent lines that look like: Symbol x y z
 - The total energy is extracted from either:
     "!    total energy              =  -xx.x Ry"  (pw.x standard energy line)
   or fallback to 'total energy' case-insensitive last occurrence.
 - If atomic coordinates are in fractional/crystal units (ATOMIC_POSITIONS crystal),
   it will attempt to use CELL_PARAMETERS if present; otherwise, it will write coordinates as-is.
"""

import sys, re, os
from ase import Atoms
from ase.io import write
import numpy as np

def find_last_block(lines, start_pattern):
    # Return index of line where start_pattern matches last, or -1
    idx = -1
    pat = re.compile(start_pattern, re.IGNORECASE)
    for i, L in enumerate(lines):
        if pat.search(L):
            idx = i
    return idx

def parse_atomic_positions_block(lines, start_idx):
    """
    Given lines and index of 'ATOMIC_POSITIONS ...' line, parse following lines that
    match: Symbol number number number  (stop at blank line or non-matching)
    Returns list of (symbol, [x,y,z]) and a flag 'is_fractional' if the header said 'crystal'
    """
    header = lines[start_idx].strip()
    is_fractional = 'crystal' in header.lower()
    coords = []
    i = start_idx + 1
    atomline_re = re.compile(r'^\s*([A-Za-z]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)')
    while i < len(lines):
        l = lines[i].rstrip()
        if l.strip() == "":
            break
        m = atomline_re.match(l)
        if m:
            sym = m.group(1)
            x = float(m.group(2)); y = float(m.group(3)); z = float(m.group(4))
            coords.append((sym, (x,y,z)))
            i += 1
        else:
            # if we encounter other text, stop reading the block
            break
    return coords, is_fractional

def parse_cell_parameters(lines):
    """
    Try to find the last CELL_PARAMETERS block (Angstrom). Return a 3x3 numpy array or None.
    """
    idx = find_last_block(lines, r'CELL_PARAMETERS')
    if idx < 0:
        return None
    mat = []
    i = idx + 1
    mat_re = re.compile(r'^\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)')
    for j in range(3):
        if i+j >= len(lines):
            return None
        m = mat_re.match(lines[i+j])
        if not m:
            return None
        a = [float(m.group(1)), float(m.group(2)), float(m.group(3))]
        mat.append(a)
    return np.array(mat)

def parse_total_energy(lines):
    """
    Find the last occurrence of total energy.
    Default PW energy line looks like:
      !    total energy              =    -10.12345678 Ry
    We'll search for lines containing '!' and 'total energy' first (preferred).
    """
    energy = None
    # search for pw exact style with '!' (preferred)
    pw_re = re.compile(r'^\s*!\s*total energy\s*=\s*([-\d.eE+]+)\s*Ry', re.IGNORECASE)
    for l in reversed(lines):
        m = pw_re.search(l)
        if m:
            energy = float(m.group(1))
            return energy, 'Ry'
    # fallback: search for 'total energy' anywhere
    any_re = re.compile(r'total energy\s*[:=]\s*([-\d.eE+]+)', re.IGNORECASE)
    for l in reversed(lines):
        m = any_re.search(l)
        if m:
            energy = float(m.group(1))
            return energy, None
    return None, None

def main():
    if len(sys.argv) < 3:
        print("Usage: parse_qe_output_ase.py <qe_output.out> <out_prefix_no_ext>")
        sys.exit(2)
    out_file = sys.argv[1]
    out_prefix = sys.argv[2]
    if not os.path.isfile(out_file):
        print("ERROR: output file not found:", out_file)
        sys.exit(1)

    with open(out_file, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    # 1) find last ATOMIC_POSITIONS block
    pos_idx = find_last_block(lines, r'ATOMIC_POSITIONS')
    if pos_idx < 0:
        print("WARN: No 'ATOMIC_POSITIONS' block found in", out_file)
        atomic_list = []
        frac = False
    else:
        atomic_list, frac = parse_atomic_positions_block(lines, pos_idx)

    # 2) find last CELL_PARAMETERS (if any)
    cell = parse_cell_parameters(lines)  # may be None

    # 3) parse energy
    energy, energy_unit = parse_total_energy(lines)

    # 4) Build ASE Atoms if atomic_list found
    if atomic_list:
        symbols = [s for s, _ in atomic_list]
        positions = [p for _, p in atomic_list]
        if frac:
            # fractional coords given -> need cell to convert to cartesian
            if cell is None:
                print("ERROR: ATOMIC_POSITIONS given in fractional/crystal but no CELL_PARAMETERS found.")
                print("Writing CIF with fractional coords may be incorrect. Aborting.")
                sys.exit(3)
            # convert fractional to cartesian: r_cart = frac @ cell
            frac_coords = np.array(positions)
            cart = np.dot(frac_coords, cell)
            atoms = Atoms(symbols=symbols, positions=cart, cell=cell, pbc=[True,True,True])
        else:
            if cell is None:
                # create a big cell from bounding box (non-periodic)
                positions_np = np.array(positions)
                # small padding
                padding = 6.0
                # build an orthorhombic cell from pos extents
                mins = positions_np.min(axis=0) - padding
                maxs = positions_np.max(axis=0) + padding
                cell_guess = np.diag(maxs - mins)
                # shift positions so they sit inside box
                shifted = positions_np - mins
                atoms = Atoms(symbols=symbols, positions=shifted, cell=cell_guess, pbc=[False,False,False])
            else:
                atoms = Atoms(symbols=symbols, positions=positions, cell=cell, pbc=[True,True,True])
    else:
        print("ERROR: no atomic coordinates parsed; cannot write CIF.")
        sys.exit(4)

    # 5) write CIF
    cif_path = f"{out_prefix}_relaxed.cif"
    try:
        write(cif_path, atoms)
        print(f"OK: wrote CIF -> {cif_path}")
    except Exception as e:
        print("ERROR: ASE failed to write CIF:", e)
        sys.exit(5)

    # 6) print short summary
    n_atoms = len(atoms)
    print("SUMMARY:", os.path.basename(out_file))
    print(f"  atoms: {n_atoms}")
    if energy is not None:
        # present energy (if in Ry, also show eV)
        if energy_unit == 'Ry':
            ev = energy * 13.605693009
            print(f"  total energy: {energy:.8f} Ry  ({ev:.6f} eV)")
        else:
            print(f"  total energy: {energy} (unit unknown)")
    else:
        print("  total energy: NOT FOUND")
    # exit success
    sys.exit(0)

if __name__ == "__main__":
    main()