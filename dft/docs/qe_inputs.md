# QE inputs

Place QE input files in dft/inputs or cif_generation/templates.
Use suitable pseudopotentials (record sources in downloaded_files/sources.md)

Key QE parameters:
- ecutwfc, ecutrho: convergence test required
- k-point mesh: denser for bulk; gamma or thin-slab kpoints for large cells
- smearing: set for metallic systems (not needed for MgH2 insulator)
