# verify_cif_generation.md

This document describes steps that cif_generation/verify_cif_generation.sh performs:
- looks for .cif files in cif_generation/ and dft/outputs/
- checks first lines for CIF header (data_)
- returns non-zero exit code if any file appears invalid

If you prefer more robust checks, use pymatgen.CifParser or ase.io.read() to parse.
