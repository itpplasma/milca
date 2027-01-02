"""Growth rate and frequency per k_y of the small Cyclone case without bracket, gk_tube_turb against GX.

usage: python3 -I growth.py NV NMU MILCA_PREFIX GX_PREFIX T0 T1 [ZONAL.csv MILCA_SHORT]

MILCA_PREFIX.{q.dat,phi.bin} and GX_PREFIX.{out.nc,big.nc} start from one initial state. Row per k_y: growth from the
norm of phi over the line and k_x at T0 and T1, frequency from the phase of phi at k_x = 0 in the middle of the
line, in units of v_t/a.
ZONAL.csv takes a row per k_x > 0 at k_y = 0: the largest difference of phi over the line and the times of MILCA_SHORT, a run with an
output per step, over the largest phi there, the mean of phi over the line and t >= T0 over its start in both codes, and the largest
difference of the mean over t >= T0 along the line, over the largest phi of the start.
"""
import sys

import netCDF4
import numpy as np


def milca(prefix):
    raw = open(prefix + ".phi.bin", "rb").read()
    nz, nkx, nky = np.frombuffer(raw[:12], np.int32)
    r = np.frombuffer(raw[12:], np.dtype([("t", "<f8"), ("phi", "<c16", (nky, nkx, nz))]))
    return r["t"], r["phi"]


def gx(prefix):
    with netCDF4.Dataset(prefix + ".big.nc") as b, netCDF4.Dataset(prefix + ".out.nc") as d:
        p, kx = np.asarray(b["Diagnostics/Phi"][:], float), np.asarray(d["Grids/kx"][:])
        return np.asarray(b["Grids/time"][:]), np.roll(p[..., 0] + 1j * p[..., 1], -int(np.argmin(abs(kx))), 2)


nv, nmu, t0, t1 = sys.argv[1], sys.argv[2], float(sys.argv[5]), float(sys.argv[6])
result = []
for t, phi in (milca(sys.argv[3]), gx(sys.argv[4])):
    m = (t >= t0 - 1e-3) & (t <= t1 + 0.1)
    t, phi = t[m], phi[m]
    size = np.log(np.linalg.norm(phi, axis=(2, 3)))
    phase = np.unwrap(np.angle(phi[:, :, 0, phi.shape[3] // 2]), axis=0)
    result.append(((size[-1] - size[0]) / (t[-1] - t[0]), -(phase[-1] - phase[0]) / (t[-1] - t[0])))
for j in range(1, len(result[0][0])):
    (a, u), (b, v) = result
    print(f"{nv},{nmu},{j / 10:.1f},{a[j]:.5f},{b[j]:.5f},{u[j]:.5f},{v[j]:.5f}", flush=True)
if len(sys.argv) > 7:
    (t, a), (u, b), (w, c) = milca(sys.argv[3]), gx(sys.argv[4]), milca(sys.argv[8])
    short = u <= w[-1] + 1e-6
    near = abs(w[:, None] - u[short]).argmin(0)
    with open(sys.argv[7], "a") as f:
        for i in range(1, (a.shape[2] + 1) // 2):
            x, y, z = a[:, 0, i], b[:, 0, i], c[near][:, 0, i]
            largest = abs(x[t >= t0].mean(axis=0) - y[u >= t0].mean(axis=0)).max() / abs(y[0]).max()
            rest = [abs(v.mean() / y[0].mean()) for v in (x[t >= t0], y[u >= t0])]
            print(f"{nv},{nmu},{i},{abs(z - y[short]).max() / abs(y[short]).max():.1e},{rest[0]:.5f},{rest[1]:.5f},{largest:.1e}", file=f)
