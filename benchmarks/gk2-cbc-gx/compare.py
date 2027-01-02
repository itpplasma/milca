"""gk_tube_turb or gk_tube_plasma (phi_out = .true.) against GX from one initial state, mode by mode.

The steps of GX end up to one step beyond those of MILCA, and times that only one code has are left out.

usage: python3 -I compare.py MILCA_PREFIX GX_PREFIX [T1 T2 ...]
MILCA_PREFIX.{q.dat,phi.bin}, GX_PREFIX.{out.nc,big.nc}
Prints at the output times of GX next to T1 ... the difference of phi over its size, both as square sums over modes
and line, for all modes, for k_y > 0 and for k_y > 0 smoothed along the line with the weights 1/4, 1/2, 1/4, which
remove the mode that alternates from point to point, and the heat flux of every species in both codes. Last the mean heat flux
from 0.3 of the run on up to five times, the same output times in both.
"""
import sys

import netCDF4
import numpy as np


def milca(prefix):
    raw = open(prefix + ".phi.bin", "rb").read()
    nz, nkx, nky = np.frombuffer(raw[:12], np.int32)
    r = np.frombuffer(raw[12:], np.dtype([("t", "<f8"), ("phi", "<c16", (nky, nkx, nz))]))
    rows = open(prefix + ".q.dat").read().splitlines()
    last = max(i for i, row in enumerate(rows) if row.startswith("#"))
    return r["t"], r["phi"], np.loadtxt(rows[last + 1 :])


def gx(prefix):
    with netCDF4.Dataset(prefix + ".big.nc") as b, netCDF4.Dataset(prefix + ".out.nc") as d:
        p, kx = np.asarray(b["Diagnostics/Phi"][:], float), np.asarray(d["Grids/kx"][:])
        phi = np.roll(p[..., 0] + 1j * p[..., 1], -int(np.argmin(abs(kx))), 2)
        return np.asarray(b["Grids/time"][:]), phi, np.asarray(d["Grids/time"][:]), np.asarray(d["Diagnostics/HeatFlux_st"][:], float)


def smooth(x):
    return (x[..., :-2] + 2 * x[..., 1:-1] + x[..., 2:]) / 4


tm, pm, qm = milca(sys.argv[1])
tg, pg, tq, qg = gx(sys.argv[2])
species = qg.shape[1]
print("| t | phi, all modes | phi, k_y > 0 | the same, smoothed |" + " Q MILCA | Q GX |" * species)
print("|---|---|---|---|" + "---|---|" * species)
for want in [float(x) for x in sys.argv[3:]] or tg[:: max(1, len(tg) // 12)]:
    k = int(np.argmin(abs(tg - want)))
    i, n, j = (int(np.argmin(abs(x - tg[k]))) for x in (tm, qm[:, 0], tq))
    if max(abs(tm[i] - tg[k]), abs(qm[n, 0] - tg[k]), abs(tq[j] - tg[k])) > 2e-4:
        continue
    d, p = pm[i] - pg[k], pg[k]
    e = [np.linalg.norm(a) / np.linalg.norm(b) for a, b in ((d, p), (d[1:], p[1:]), (smooth(d[1:]), smooth(p[1:])))]
    flux = " | ".join(f"{qm[n, 2 + s]:.5f} | {qg[j, s]:.5f}" for s in range(species))
    print(f"| {tg[k]:.4f} | {e[0]:.1e} | {e[1]:.1e} | {e[2]:.1e} | {flux} |")
near = abs(qm[:, 0][:, None] - tq).argmin(0)
t0 = 0.3 * tq[-1]
for end in np.linspace(t0, tq[-1], 6)[1:]:
    m = (tq >= t0) & (tq <= end) & (abs(qm[near, 0] - tq) < 2e-4)
    print(f"mean heat flux for t = {t0:.1f} .. {end:.1f}:", "  ".join(f"{qm[near[m], 2 + s].mean():.4f} {qg[m, s].mean():.4f}" for s in range(species)))
