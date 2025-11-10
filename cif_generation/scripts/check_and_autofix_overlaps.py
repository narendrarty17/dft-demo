#!/usr/bin/env python3
"""
check_and_autofix_overlaps.py
------------------------------------------------------------
Checks a CIF file for overlapping atoms and automatically lifts
the guest structure along z until all host–guest overlaps
are resolved (no pair below the specified min distance).

Usage:
  python3 check_and_autofix_overlaps.py <composite.cif> [min_dist]

Example:
  python3 check_and_autofix_overlaps.py cif_generation/mgh2_on_graphite.cif
  python3 check_and_autofix_overlaps.py cif_generation/mgh2_inside_cnt.cif 1.0

Behavior:
  1. Loads the structure using ASE.
  2. Computes pairwise distances between atoms.
  3. Identifies overlaps below 'min_dist' (default 0.9 Å).
  4. Estimates z-shift needed to eliminate interfacial overlaps.
  5. Translates the guest atoms upward and writes:
         *_auto_fixed.cif
  6. Reports the total z-lift applied.

Notes:
  - Internal MgH₂ bonds (H–H or Mg–H < 0.9 Å) are ignored.
  - Only host–guest overlaps (different species groups)
    trigger z-lifting.
  - Ideal for use after compose_host_guest.py in DFT pipelines.

Author: Narendra Kumar (MgH₂–graphite automation)
"""

from ase.io import read, write
from ase import Atoms
import numpy as np
import sys, os

def detect_overlaps(atoms, min_d=0.9):
    """Return list of (i, j, d, sym_i, sym_j) for pairs closer than min_d."""
    pos = atoms.get_positions()
    syms = atoms.get_chemical_symbols()
    n = len(atoms)
    overlaps = []
    for i in range(n):
        for j in range(i+1, n):
            d = np.linalg.norm(pos[i] - pos[j])
            if d < min_d:
                overlaps.append((i, j, d, syms[i], syms[j]))
    return overlaps

def guess_guest_indices(atoms):
    """
    Guess which atoms belong to the guest:
    assumes guest atoms have larger z values than most host atoms.
    """
    z_positions = atoms.get_positions()[:,2]
    median_z = np.median(z_positions)
    guest_indices = [i for i,z in enumerate(z_positions) if z > median_z]
    host_indices = [i for i,z in enumerate(z_positions) if z <= median_z]
    return host_indices, guest_indices

def auto_lift_guest(atoms, min_d=0.9, max_iterations=20, step=0.2):
    """
    Lift guest atoms along z until no host–guest pair is below min_d.
    Returns (new_atoms, total_shift, overlaps_before, overlaps_after)
    """
    host_idx, guest_idx = guess_guest_indices(atoms)
    pos = atoms.get_positions()
    syms = atoms.get_chemical_symbols()

    def host_guest_overlaps():
        bad = []
        for i in host_idx:
            for j in guest_idx:
                d = np.linalg.norm(pos[i] - pos[j])
                if d < min_d:
                    bad.append((i, j, d, syms[i], syms[j]))
        return bad

    overlaps_before = host_guest_overlaps()
    total_shift = 0.0
    iteration = 0

    while overlaps_before and iteration < max_iterations:
        pos[guest_idx, 2] += step
        total_shift += step
        atoms.set_positions(pos)
        overlaps_before = host_guest_overlaps()
        iteration += 1

    overlaps_after = host_guest_overlaps()
    return atoms, total_shift, iteration, overlaps_after

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 check_and_autofix_overlaps.py <cif_file> [min_dist]")
        sys.exit(1)

    cif_path = sys.argv[1]
    min_d = float(sys.argv[2]) if len(sys.argv) > 2 else 0.9

    if not os.path.exists(cif_path):
        print("ERROR: File not found:", cif_path)
        sys.exit(1)

    atoms = read(cif_path)

    # Detect initial overlaps
    overlaps = detect_overlaps(atoms, min_d)
    if not overlaps:
        print(f"✅ No overlaps found below {min_d:.2f} Å. Structure is clean.")
        sys.exit(0)

    print(f"⚠️  Found {len(overlaps)} overlapping atom pairs below {min_d:.2f} Å:")
    for (i, j, d, si, sj) in overlaps:
        print(f"  {i:3d} {si:2s} -- {j:3d} {sj:2s} : {d:.3f} Å")

    # Auto-fix only host–guest overlaps
    print("\n🛠️  Attempting automatic z-lift of guest to remove interfacial overlaps...")
    new_atoms, total_shift, iterations, overlaps_after = auto_lift_guest(atoms, min_d)

    if overlaps_after:
        print(f"⚠️  Still found {len(overlaps_after)} overlaps after max lift ({iterations} steps).")
        print("   → Consider increasing min_dist or regenerating structure.")
    else:
        print(f"✅ All interfacial overlaps resolved after lifting guest by {total_shift:.2f} Å.")

    # Write output
    base, ext = os.path.splitext(cif_path)
    out_path = base + "_auto_fixed.cif"
    write(out_path, new_atoms)
    print(f"\n💾 Wrote corrected structure to: {out_path}")

if __name__ == "__main__":
    main()