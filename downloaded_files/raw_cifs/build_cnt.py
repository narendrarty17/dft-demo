from ase.build import nanotube
from ase.io import write

# Create an armchair CNT (10,10) with 10 unit cells along the tube axis
cnt = nanotube(10, 10, length=10)

# Save to CIF
write("CNT_10_10.cif", cnt)