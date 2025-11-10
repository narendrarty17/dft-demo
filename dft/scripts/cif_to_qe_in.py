#!/usr/bin/env python3
"""
cif_to_qe_in.py  (ASE-based version)

Convert a structure file (CIF or POSCAR/VASP) into a Quantum ESPRESSO pw.x input file (.in).
This version uses ASE to read structures (no dependency on pymatgen.io.qe).

Features:
 - Accepts CIF, POSCAR (POSCAR, .poscar, .vasp), and other formats supported by ASE.
 - Optional automatic k-point estimation (--auto_kpoints).
 - Optional insertion of ATOMIC_SPECIES entries using a built-in pseudo map
   (use --use-default-pseudos; ensure UPF files are in --pseudo_dir).
 - Default pseudo directory: downloaded_files/pseudos
 - Writes the .in file into --out or dft/inputs/<prefix>.in by default.

Usage examples (from project root):
  # MgH2 on graphite (auto-kpoints, use default pseudos)
  python3 dft/scripts/cif_to_qe_in.py \
    cif_generation/mgh2_on_graphite_fixed_auto_fixed.cif \
    --prefix mgh2_on_graphite \
    --out dft/inputs/mgh2_on_graphite.in \
    --calc relax --ecutwfc 60 --ecutrho 480 --auto_kpoints \
    --use-default-pseudos

  # MgH2 inside CNT
  python3 dft/scripts/cif_to_qe_in.py \
    cif_generation/mgh2_inside_cnt.cif \
    --prefix mgh2_inside_cnt \
    --out dft/inputs/mgh2_inside_cnt.in \
    --calc relax --ecutwfc 60 --ecutrho 480 --auto_kpoints \
    --use-default-pseudos

  # Vacancy in MgH2(CIF)
  python3 dft/scripts/cif_to_qe_in.py \
  cif_generation/MgH2_vac_Mg1_2x2x2_center.cif \
  --prefix mgh2_vac_mg \
  --out dft/inputs/mgh2_vac_mg_using_cif.in \
  --calc relax --ecutwfc 60 --ecutrho 480 --auto_kpoints \
  --use-default-pseudos

  # POSCAR example (vacancy POSCAR)
  python3 dft/scripts/cif_to_qe_in.py \
    cif_generation/MgH2_vac_Mg1_2x2x2_center.poscar \
    --prefix mgh2_vac_mg --out dft/inputs/mgh2_vac_mg.in \
    --calc relax --ngkpt 2 2 2 --use-default-pseudos

Notes:
 - This script writes a minimal but complete PW input (CONTROL, SYSTEM, ELECTRONS,
   ATOMIC_SPECIES (optional), CELL_PARAMETERS, ATOMIC_POSITIONS, K_POINTS).
 - You must place the referenced UPF files in `downloaded_files/pseudos/` (or pass --pseudo_dir).
 - For production DFT runs, tune ecut, k-points and pseudopotential choice carefully.

Dependencies:
  pip install ase

Author: Narendra Kumar (updated ASE version)
"""
import argparse
import os
import math
import sys
from ase.io import read
from ase.data import atomic_masses, atomic_numbers

# ---------------------------
# Default pseudopotential mapping (edit to match your UPF filenames)
# ---------------------------
DEFAULT_PSEUDO_MAP = {
    "Mg": "Mg.pbe-n-kjpaw_psl.0.3.0.UPF",
    "H":  "H.pbe-rrkjus_psl.1.0.0.UPF",
    "C":  "C.pbe-n-kjpaw_psl.1.0.0.UPF"
}

# ---------------------------
# Helper: estimate k-point grid (heuristic)
# ---------------------------
def estimate_kpoints_from_cell(atoms, target_density=0.15):
    """
    Estimate a simple automatic k-point grid from cell lengths.
    target_density: smaller -> denser grid (heuristic).
    Returns a list [nx, ny, nz] (integers).
    """
    # get cell lengths (Å)
    a, b, c, alpha, beta, gamma = atoms.get_cell_lengths_and_angles()
    # use reciprocal length ~ 2*pi/length
    recip_a = 2.0 * math.pi / a if a > 1e-8 else 1.0
    recip_b = 2.0 * math.pi / b if b > 1e-8 else 1.0
    recip_c = 2.0 * math.pi / c if c > 1e-8 else 1.0

    nx = max(1, int(math.ceil(recip_a / target_density)))
    ny = max(1, int(math.ceil(recip_b / target_density)))
    nz = max(1, int(math.ceil(recip_c / target_density)))

    # cap so we don't accidentally request huge meshes
    nx = min(nx, 64)
    ny = min(ny, 64)
    nz = min(nz, 64)
    return [nx, ny, nz]

# ---------------------------
# Build ATOMIC_SPECIES lines based on DEFAULT_PSEUDO_MAP
# ---------------------------
def build_atomic_species_lines(atoms, pseudo_map, pseudo_dir):
    """
    atoms: ASE Atoms object
    pseudo_map: dict symbol -> UPF filename
    pseudo_dir: directory where UPF files are stored
    Returns (lines, missing_list). 'lines' is a list of strings for ATOMIC_SPECIES.
    """
    syms = sorted(set(atoms.get_chemical_symbols()))
    lines = []
    missing = []
    for s in syms:
        if s in pseudo_map:
            fname = pseudo_map[s]
            fullpath = os.path.join(pseudo_dir, fname)
            if not os.path.exists(fullpath):
                missing.append(fullpath)
            # atomic mass from ase data (fallback to 0.0 if unknown)
            try:
                Z = atomic_numbers[s]
                mass = atomic_masses[Z]
            except Exception:
                mass = 0.0
            lines.append(f"{s} {mass:.5f} {fname}")
        else:
            missing.append(s)
            lines.append(f"# MISSING_PSEUDO {s} 0.0 MISSING.UPF")
    return lines, missing

# ---------------------------
# Build PW input text using ASE atoms
# ---------------------------
def build_pw_text_from_ase(atoms, control, system, kpoints_grid, atomic_species_lines=None):
    """
    atoms: ASE Atoms
    control: dict with keys calculation, prefix, outdir, pseudo_dir
    system: dict with ecutwfc and ecutrho
    kpoints_grid: dict {'ngkpt':[nx,ny,nz], 'offset':[ix,iy,iz]}
    atomic_species_lines: optional list of ATOMIC_SPECIES strings
    Returns the full input text as a string.
    """
    lines = []
    # CONTROL
    lines.append("&CONTROL")
    lines.append(f"  calculation = '{control.get('calculation','relax')}'")
    lines.append(f"  prefix = '{control.get('prefix','qe_job')}'")
    lines.append(f"  outdir = '{control.get('outdir','./tmp')}'")
    lines.append(f"  pseudo_dir = '{control.get('pseudo_dir','./pseudos')}'")
    lines.append("/\n")

    # SYSTEM
    lines.append("&SYSTEM")
    if 'ecutwfc' in system:
        lines.append(f"  ecutwfc = {system['ecutwfc']}")
    if 'ecutrho' in system:
        lines.append(f"  ecutrho = {system['ecutrho']}")
    lines.append("/\n")

    # ELECTRONS (some sensible defaults)
    lines.append("&ELECTRONS")
    lines.append("  conv_thr = 1.0d-6")
    lines.append("  mixing_beta = 0.7")
    lines.append("/\n")

    # ATOMIC_SPECIES (optional)
    if atomic_species_lines:
        lines.append("ATOMIC_SPECIES")
        lines.extend(atomic_species_lines)
        lines.append("")

    # CELL_PARAMETERS
    lines.append("CELL_PARAMETERS angstrom")
    for v in atoms.get_cell():
        lines.append(f"  {v[0]:.12f} {v[1]:.12f} {v[2]:.12f}")
    lines.append("")

    # ATOMIC_POSITIONS
    lines.append("ATOMIC_POSITIONS angstrom")
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    for s, p in zip(syms, pos):
        lines.append(f"  {s:2s}  {p[0]:.12f}  {p[1]:.12f}  {p[2]:.12f}")
    lines.append("")

    # K_POINTS automatic
    nx, ny, nz = kpoints_grid.get('ngkpt', [1,1,1])
    lines.append("K_POINTS automatic")
    lines.append(f"  {nx} {ny} {nz}  {kpoints_grid.get('offset',[0,0,0])[0]} {kpoints_grid.get('offset',[0,0,0])[1]} {kpoints_grid.get('offset',[0,0,0])[2]}")

    return "\n".join(lines)

# ---------------------------
# CLI / main
# ---------------------------
def main():
    parser = argparse.ArgumentParser(description="Convert CIF/POSCAR to Quantum ESPRESSO PW input (.in) using ASE.")
    parser.add_argument('structure_file', help='Path to CIF or POSCAR (VASP) file (ASE-readable)')
    parser.add_argument('--prefix', default='qe_job', help='Prefix (QE job name)')
    parser.add_argument('--out', default=None, help='Output .in file path (default: dft/inputs/<prefix>.in)')
    parser.add_argument('--calc', default='relax', choices=['scf','relax','vc-relax'], help='QE calculation type (default relax)')
    parser.add_argument('--ecutwfc', type=float, default=60.0, help='ecutwfc in Ry (default 60)')
    parser.add_argument('--ecutrho', type=float, default=480.0, help='ecutrho in Ry (default 480)')
    parser.add_argument('--ngkpt', type=int, nargs=3, help='Explicit k-point grid (nx ny nz). If omitted, use --auto_kpoints or default 1 1 1')
    parser.add_argument('--offset', type=int, nargs=3, default=(0,0,0), help='k-point offset integers (default 0 0 0)')
    parser.add_argument('--auto_kpoints', action='store_true', help='Auto estimate k-point grid from cell size (heuristic)')
    parser.add_argument('--pseudo_dir', default='downloaded_files/pseudos', help='Directory for pseudopotential files (UPF). Default: downloaded_files/pseudos')
    parser.add_argument('--use-default-pseudos', action='store_true', help='Insert ATOMIC_SPECIES using built-in pseudo map (DEFAULT_PSEUDO_MAP)')
    args = parser.parse_args()

    if not os.path.exists(args.structure_file):
        raise SystemExit(f"ERROR: input file not found: {args.structure_file}")

    # Read structure with ASE (ASE infers format; supports CIF, POSCAR, etc.)
    try:
        atoms = read(args.structure_file)
    except Exception as e:
        raise SystemExit(f"ERROR reading structure with ASE: {e}")

    # Basic reporting
    syms = sorted(set(atoms.get_chemical_symbols()))
    nat = len(atoms)
    a, b, c, alpha, beta, gamma = atoms.get_cell_lengths_and_angles()
    print(f"Loaded: {args.structure_file}")
    print(f"  Elements: {syms}")
    print(f"  Atoms   : {nat}")
    print(f"  Cell (Å): a={a:.4f}, b={b:.4f}, c={c:.4f}")

    # Prepare control/system dictionaries
    control = {
        "calculation": args.calc,
        "prefix": args.prefix,
        "outdir": "./tmp",
        "pseudo_dir": args.pseudo_dir
    }
    system = {
        "ecutwfc": args.ecutwfc,
        "ecutrho": args.ecutrho
    }

    # Determine kpoints
    if args.ngkpt:
        ngkpt = list(args.ngkpt)
    elif args.auto_kpoints:
        ngkpt = estimate_kpoints_from_cell(atoms)
    else:
        ngkpt = [1,1,1]

    kpoints_grid = {"ngkpt": ngkpt, "offset": list(args.offset)}

    # Optionally build ATOMIC_SPECIES lines
    atomic_species_lines = None
    missing = []
    if args.use_default_pseudos:
        if not os.path.isdir(args.pseudo_dir):
            raise SystemExit(f"ERROR: pseudo_dir does not exist: {args.pseudo_dir}\nCreate it and place UPF files there or disable --use-default-pseudos.")
        atomic_species_lines, missing = build_atomic_species_lines(atoms, DEFAULT_PSEUDO_MAP, args.pseudo_dir)
        if missing:
            print("WARNING: Missing pseudos or mappings for:")
            for m in missing:
                print("  ", m)
            print("Proceeding, but please ensure the UPF filenames above exist in", args.pseudo_dir)
        else:
            print("ATOMIC_SPECIES will be inserted from:", args.pseudo_dir)

    # Build the final PW input text
    pw_text = build_pw_text_from_ase(atoms, control, system, kpoints_grid, atomic_species_lines)

    # Write output
    out_path = args.out or f"dft/inputs/{args.prefix}.in"
    out_dir = os.path.dirname(out_path)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    with open(out_path, "w") as fh:
        fh.write(pw_text)

    # Summary
    print(f"\nWrote QE input: {out_path}")
    print("  Summary:")
    print(f"    prefix   : {args.prefix}")
    print(f"    calc     : {args.calc}")
    print(f"    ecutwfc  : {args.ecutwfc} Ry")
    print(f"    ecutrho  : {args.ecutrho} Ry")
    print(f"    k-points : {ngkpt}  offset {list(args.offset)}")
    print(f"    pseudo_dir: {args.pseudo_dir}")
    if args.use_default_pseudos:
        print("    Note: ATOMIC_SPECIES was inserted from DEFAULT_PSEUDO_MAP (verify UPF filenames).")
    else:
        print("    Note: ATOMIC_SPECIES not inserted automatically. Add ATOMIC_SPECIES to the .in file if needed.")

    print("\nNext steps:")
    print(f"  - Ensure UPF files exist in {args.pseudo_dir}")
    print(f"  - Run QE: pw.x < {out_path} > {args.prefix}.out")

if __name__ == "__main__":
    main()