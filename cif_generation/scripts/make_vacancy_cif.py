#!/usr/bin/env python3
"""
make_vacancy_cif.py
------------------------------------------------------------
Create CIFs with vacancy defects from a pristine CIF (e.g., MgH2).
Build a supercell, remove selected atoms (Mg or H), and export
the defective CIF(s) for DFT or visualization.

------------------------------------------------------------
USAGE EXAMPLES
------------------------------------------------------------

Example 1:
  python3 make_vacancy_cif.py --input downloaded_files/raw_cifs/MgH2.cif \
      --species Mg --n_vac 1 --supercell 2 2 2 --mode center --outdir cif_generation/

👉 What it does:
  - Creates a 2×2×2 supercell of pristine MgH₂.
  - Removes **1 magnesium atom** (Mg vacancy).
  - The atom removed is the one **closest to the supercell center**,
    ensuring the defect is visually isolated and away from periodic boundaries.
  - Output: `MgH2_vac_Mg1_2x2x2_center.cif`
  - Use this for studying **magnesium vacancy defects** (e.g., to compute defect
    formation energy or visualize vacancy-induced distortion).

------------------------------------------------------------

Example 2:
  python3 make_vacancy_cif.py --input downloaded_files/raw_cifs/MgH2.cif \
      --species H --n_vac 2 --supercell 3 3 1 --mode random --seed 42

👉 What it does:
  - Builds a 3×3×1 supercell of MgH₂ (wider in x–y, thin in z).
  - Removes **2 hydrogen atoms** chosen **randomly** (controlled by seed=42).
  - This generates a structure with **two hydrogen vacancies** located at
    random positions in the lattice.
  - Output: `MgH2_vac_H2_3x3x1_random.cif`
  - Useful for simulating **hydrogen desorption** or vacancy clustering
    during dehydrogenation cycles.

------------------------------------------------------------
OPTIONS SUMMARY
------------------------------------------------------------
  --input        : Input pristine CIF file (required)
  --species      : Element symbol to remove ('Mg' or 'H')
  --n_vac        : Number of vacancies to create (default = 1)
  --supercell    : Supercell replication factors (nx ny nz)
                   Default = (2,2,2)
  --mode         : 'center' → remove atoms near cell center
                   'random' → remove random atoms
  --outdir       : Output directory for defective CIF(s)
                   Default = ./vacancy_cifs
  --write_poscar : Also write POSCAR (VASP format)
  --seed         : Random number seed for reproducibility
                   (only used when mode='random')

------------------------------------------------------------
Example outputs:
  MgH2_vac_Mg1_2x2x2_center.cif
  MgH2_vac_H2_3x3x1_random.cif

Author: Narendra Kumar (Hydrogen Storage / DFT–MD Workflow)
"""
import argparse
import os
import sys
import numpy as np
from ase.io import read, write
from ase import Atoms

def ensure_dir(d):
    if not os.path.exists(d):
        os.makedirs(d, exist_ok=True)

def atom_indices_of_species(atoms, species):
    # species can be exact symbol or list like ['H','Mg']
    syms = np.array([a.symbol for a in atoms])
    return np.where(syms == species)[0].tolist()

def find_atoms_nearest_center(atoms, candidates, n):
    cell = atoms.get_cell()
    # center in cartesian coords
    # use center of cell (not COM) to place vacancy visually at center
    corners = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])
    center_cart = 0.5 * (cell[0] + cell[1] + cell[2])
    positions = atoms.get_positions()
    dists = np.linalg.norm(positions[candidates] - center_cart, axis=1)
    # sort candidate indices by distance
    order = np.argsort(dists)
    chosen = [candidates[i] for i in order[:n]]
    return chosen

def create_vacancies(atoms, species, n_vac=1, mode='center', seed=None):
    candidates = atom_indices_of_species(atoms, species)
    if len(candidates) == 0:
        raise ValueError(f"No atoms of species '{species}' found in the structure.")
    if n_vac > len(candidates):
        raise ValueError(f"Requested {n_vac} vacancies but only {len(candidates)} '{species}' atoms available.")

    if mode == 'center':
        chosen = find_atoms_nearest_center(atoms, candidates, n_vac)
    elif mode == 'random':
        rng = np.random.default_rng(seed)
        chosen = list(rng.choice(candidates, size=n_vac, replace=False))
    else:
        raise ValueError("mode must be 'center' or 'random'")

    # create a copy and delete indices (delete in reverse order so indices don't shift)
    new_atoms = atoms.copy()
    for idx in sorted(chosen, reverse=True):
        del new_atoms[idx]
    return new_atoms, chosen

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, help='Input CIF file (pristine MgH2)')
    parser.add_argument('--species', required=True, help="Species to remove, e.g. 'Mg' or 'H'")
    parser.add_argument('--n_vac', type=int, default=1, help='Number of vacancies to create')
    parser.add_argument('--supercell', type=int, nargs=3, default=(2,2,2), help='Supercell replication (nx ny nz)')
    parser.add_argument('--mode', choices=['center','random'], default='center', help='Which atoms to remove')
    parser.add_argument('--outdir', default='vacancy_cifs', help='Output directory')
    parser.add_argument('--write_poscar', action='store_true', help='Also write POSCAR (VASP) file')
    parser.add_argument('--seed', type=int, default=None, help='Random seed for random mode')
    args = parser.parse_args()

    if not os.path.isfile(args.input):
        print("ERROR: input CIF not found:", args.input, file=sys.stderr)
        sys.exit(2)

    ensure_dir(args.outdir)

    atoms = read(args.input)
    # create supercell
    nx, ny, nz = args.supercell
    if (nx,ny,nz) != (1,1,1):
        atoms = atoms.repeat((nx,ny,nz))

    try:
        defective, removed_indices = create_vacancies(atoms, args.species, n_vac=args.n_vac, mode=args.mode, seed=args.seed)
    except ValueError as e:
        print("ERROR:", e, file=sys.stderr)
        sys.exit(3)

    # build output filename describing the defect
    base = os.path.splitext(os.path.basename(args.input))[0]
    mode_tag = f"{args.mode}"
    sc_tag = f"{nx}x{ny}x{nz}"
    out_name = f"{base}_vac_{args.species}{args.n_vac}_{sc_tag}_{mode_tag}.cif"
    out_path = os.path.join(args.outdir, out_name)
    write(out_path, defective)
    print(f"WROTE: {out_path}")
    print(f"Removed atom indices (in supercell): {removed_indices}")

    if args.write_poscar:
        poscar_name = out_name.replace('.cif','_POSCAR')
        poscar_path = os.path.join(args.outdir, poscar_name)
        write(poscar_path, defective, format='vasp')
        print(f"WROTE: {poscar_path}")

if __name__ == '__main__':
    main()
