"""Print k_y, omega, gamma at the last diagnostic time of GX .out.nc files.
usage: python3 gx_omega.py RUN.out.nc..."""
import sys

import netCDF4

for path in sys.argv[1:]:
    d = netCDF4.Dataset(path)
    ky = d["Grids/ky"][:]
    om = d["Diagnostics/omega_kxkyt"][:]
    print(f"# {path}")
    for j in range(1, len(ky)):
        print(f"{ky[j]:.2f} {om[-1, j, 0, 0]:.8f} {om[-1, j, 0, 1]:.8f}")
