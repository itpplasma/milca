"""Potential of GX in the tiny box of CTest gk_tube_gx, averaged over the line, per k_y and k_x.

usage: python3 -I tiny_box.py LINEAR_GX_PREFIX T NONLINEAR_GX_PREFIX T > test/data/gk-cbc/gx_tiny_box.csv
GX_PREFIX.{out.nc,big.nc} come from linear.sh and same_state.sh with NX=16 NY=10, see README.md.
"""
import sys

import netCDF4
import numpy as np

print("# GX 3865a53 (MIT), tiny box of CTest gk_tube_gx. Rows q: run, t, heat flux of ions and electrons. Rows p: run, k_y and k_x in the")
print("# order of the transform from 1, mean of phi over the line, real and imaginary part. Run 1 without the bracket, run 2 with it.")
for run in (1, 2):
    prefix, want = sys.argv[2 * run - 1], float(sys.argv[2 * run])
    with netCDF4.Dataset(prefix + ".big.nc") as b, netCDF4.Dataset(prefix + ".out.nc") as d:
        t, tq, kx = (np.asarray(x[:]) for x in (b["Grids/time"], d["Grids/time"], d["Grids/kx"]))
        k, n = (int(np.argmin(abs(x - want))) for x in (t, tq))
        assert abs(t[k] - want) < 1e-4 and abs(tq[n] - want) < 1e-4
        phi = np.asarray(b["Diagnostics/Phi"][k], float)
        q = np.asarray(d["Diagnostics/HeatFlux_st"][n], float)
    mean = np.roll((phi[..., 0] + 1j * phi[..., 1]).mean(axis=-1), -int(np.argmin(abs(kx))), 1)
    print(f"q {run} {t[k]:.4f} {q[0]:.7e} {q[1]:.7e}")
    for (j, i), v in np.ndenumerate(mean):
        print(f"p {run} {j + 1} {i + 1} {v.real:.7e} {v.imag:.7e}")
