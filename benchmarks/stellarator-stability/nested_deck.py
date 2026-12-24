"""Input of nested_equilibrium with the boundary and profiles of a VMEC file.

python nested_deck.py WOUT MAP_MPOL MAP_NTOR ELEMENTS SMOOTH_START OUT.nml
SMOOTH_START is m,n of the first level. Boundary harmonics with m, |n| <= 8, no current.
"""

import sys

import numpy as np
from netCDF4 import Dataset

wout, mpol, ntor, elements, start, out = sys.argv[1:7]
w = Dataset(wout)
nfp = int(w["nfp"][...])
lines = [
    "&nested_input",
    f"  nfp = {nfp}, mpol = 8, ntor = 8, radial_elements = {elements}",
    f"  map_mpol = {mpol}, map_ntor = {ntor}, smooth_start = {start}",
    f"  phiedge = {abs(w['phi'][-1]):.12f}",
]
for m, n, r, z in zip(w["xm"][:], w["xn"][:], w["rmnc"][-1], w["zmns"][-1]):
    m, n = int(m), int(n) // nfp
    if m <= 8 and abs(n) <= 8 and abs(r) + abs(z) > 1e-9:
        lines.append(f"  rbc({n},{m}) = {r:.12e}, zbs({n},{m}) = {z:.12e}")
am = np.trim_zeros(np.array(w["am"][:]), "b")
profiles = {
    "iota": np.trim_zeros(np.array(w["ai"][:]), "b"),
    # presf carries pres_scale, am does not
    "pressure": am * w["presf"][0] / am[0],
    "raxis_cc": w["raxis_cc"][:],
    "zaxis_cs": w["zaxis_cs"][:],
}
for name, values in profiles.items():
    lines.append(f"  {name} = " + ", ".join(f"{v:.12e}" for v in values))
lines += ["  tolerance = 1e-10, wout_file = 'wout.nc'", "/"]
with open(out, "w") as f:
    f.write("\n".join(lines) + "\n")
