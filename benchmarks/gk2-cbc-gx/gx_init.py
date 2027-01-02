"""GX restart file holding MILCA's initial state (gk_nl_random_state): the
density moment G_00 = amp exp(i ph) on every dealiased mode except (0, 0),
constant along z, with the phases ph from Marsaglia's xorshift64 seeded as
in MILCA, the same for every species.
usage: python3 gx_init.py OUT.nc NX NY NZ NM NL AMP SEED [SPECIES]"""
import sys

import numpy as np
from netCDF4 import Dataset

out = sys.argv[1]
nx, ny, nz, nm, nl = map(int, sys.argv[2:7])
amp, seed = float(sys.argv[7]), int(sys.argv[8])
species = int(sys.argv[9]) if len(sys.argv) > 9 else 1
nky, nkx = 1 + (ny - 1) // 3, 1 + 2 * ((nx - 1) // 3)
ikx = [i if i <= (nkx - 1) // 2 else i - nkx for i in range(nkx)]
mask = (1 << 64) - 1
r = (88172645463325252 + seed) & mask
g = np.zeros((1, nm, nl, nz, nkx, nky, 2), dtype=np.float32)
for j in range(nky):
    for i in range(nkx):
        if (i == 0 and j == 0) or (j == 0 and ikx[i] < 0):
            continue
        r ^= (r << 13) & mask
        r ^= r >> 7
        r ^= (r << 17) & mask
        ph = 2 * np.pi * ((r >> 11) / 2.0**53)
        g[0, 0, 0, :, i, j] = amp * np.cos(ph), amp * np.sin(ph)
for i in range(nkx):
    if ikx[i] < 0:
        c = ikx.index(-ikx[i])
        g[0, 0, 0, :, i, 0, 0] = g[0, 0, 0, :, c, 0, 0]
        g[0, 0, 0, :, i, 0, 1] = -g[0, 0, 0, :, c, 0, 1]
with Dataset(out, "w") as f:
    for name, n in (("Nspecies", species), ("ri", 2), ("Nz", nz), ("Nkx", nkx), ("Nky", nky), ("Nl", nl), ("Nm", nm)):
        f.createDimension(name, n)
    f.createVariable("G", "f4", ("Nspecies", "Nm", "Nl", "Nz", "Nkx", "Nky", "ri"))[:] = np.repeat(g, species, axis=0)
    f.createVariable("time", "f8", ())[...] = 0.0
