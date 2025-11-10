#!/usr/bin/env python3
"""
compose_host_guest.py
Usage:
    1. MgH₂ on Graphite surface
    python3 compose_host_guest.py --host downloaded_files/raw_cifs/graphite.cif \
                                    --guest downloaded_files/raw_cifs/MgH2.cif \
                                    --mode surface --out cif_generation/mgh2_on_graphite.cif

    2. Molecule inside Carbon Nanotube
    python3 cif_generation/scripts/compose_host_guest.py \
        --host downloaded_files/raw_cifs/cnt_10_10.cif \
        --guest downloaded_files/raw_cifs/MgH2.cif \
        --mode inside \
        --out cif_generation/mgh2_inside_cnt.cif


Modes:
  surface    -> places guest above graphite surface at a specified height (default 3.0 Å)
  inside     -> place guest inside host volume (for CNT)
  center     -> center guest in host cell (useful for isolated cavities)
Options:
  --height   -> for surface mode (float, Angstrom)
  --offset   -> (x,y) offset to shift guest relative to host center
"""
import argparse
from ase.io import read, write
from ase.geometry import get_distances
from ase import Atoms
import numpy as np
import os

def center_translate(host, guest, mode='center', height=3.0, offset=(0,0)):
    # Get centers
    host_com = host.get_center_of_mass()
    guest_com = guest.get_center_of_mass()
    # basic centering in xy to host_com
    shift = host_com - guest_com
    shift[2] = 0.0
    # apply custom offsets
    shift[0] += offset[0]
    shift[1] += offset[1]

    if mode == 'surface':
        # raise guest above host surface by height
        # approximate host top z using max atomic z
        host_max_z = max(host.get_positions()[:,2])
        # put guest COM at host_max_z + height
        new_guest_z = host_max_z + height + (guest_com[2] - min(guest.get_positions()[:,2]))
        shift[2] = new_guest_z - guest_com[2]
    elif mode == 'inside':
        # attempt to center guest along host axis (CNT case)
        # set guest_com z to host_com z
        shift[2] = host_com[2] - guest_com[2]
    else:
        # center mode: maintain existing z offset (no change)
        shift[2] = host_com[2] - guest_com[2]

    guest.translate(shift)
    return host + guest

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--host', required=True)
    parser.add_argument('--guest', required=True)
    parser.add_argument('--mode', choices=['surface','inside','center'], default='surface')
    parser.add_argument('--height', type=float, default=3.0)
    parser.add_argument('--offset', type=float, nargs=2, default=(0.0,0.0))
    parser.add_argument('--out', default=None)
    args = parser.parse_args()

    host = read(args.host)
    guest = read(args.guest)
    composite = center_translate(host, guest, mode=args.mode, height=args.height, offset=tuple(args.offset))

    out = args.out or os.path.join("cif_generation", "composite.cif")
    write(out, composite)
    print("Wrote composite CIF to", out)

if __name__ == "__main__":
    main()
