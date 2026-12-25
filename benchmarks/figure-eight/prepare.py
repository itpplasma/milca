#!/usr/bin/env python3
"""Inputs of a figure-eight stellarator for GVEC and MILCA: prepare.py EXAMPLE NMAX

EXAMPLE is the directory test-CI/examples/axisNB_N2-12 of GVEC (MIT licence). Its curve and normal are tabulated to about
1e-5. This script takes their Fourier series up to the harmonic NMAX (per turn) with the symmetry of the machine and derives
one orthonormal frame, so that both codes get the same geometry: `figure-eight.nml` for MILCA, `fig8.nc` and
`parameter.ini` for GVEC.
"""
import re
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

ELEMENTS, MODES = 4, (8, 14)
example, nmax = Path(sys.argv[1]), int(sys.argv[2])
source = next(example.glob("*.nc"))
with Dataset(source) as d:
    axis, edge = d["axis"].variables, d["boundary"].variables
    nfp, first = int(d["NFP"][...]), float(axis["zeta(:)"][0])
    curve, normal = (np.asarray(axis[k][:]).T for k in ("xyz(::)", "Nxyz(::)"))
    x, y = (np.asarray(edge[k][:]) for k in ("X(::)", "Y(::)"))
    theta, zeta = (np.asarray(edge[k][:]) for k in ("theta(:)", "zeta(:)"))
    mb, nb = int(edge["m_max"][...]), int(edge["n_max"][...])
order = np.arange(nmax + 1)


def series(q):
    # Cosine coefficients of x, sine ones of y and z. Turning by pi about z maps one of the two
    # periods to the other, so x and y have odd and z even harmonics.
    c = 2 * np.fft.fft(q, axis=0)[: nmax + 1] / len(q) * np.exp(-1j * order * first)[:, None]
    c[0] /= 2
    cosine, sine = np.zeros((nmax + 1, 3)), np.zeros((nmax + 1, 3))
    odd = order % 2 == 1
    cosine[odd, 0], sine[odd, 1], sine[~odd, 2] = c[odd, 0].real, -c[odd, 1].imag, -c[~odd, 2].imag
    sine[0] = 0
    return cosine, sine


def value(cs, t, slope=False):
    phase = np.outer(t, order)
    if slope:
        return -np.sin(phase) @ (order[:, None] * cs[0]) + np.cos(phase) @ (order[:, None] * cs[1])
    return np.cos(phase) @ cs[0] + np.sin(phase) @ cs[1]


def unit(v):
    return v / np.linalg.norm(v, axis=1)[:, None]


if nfp != 2:
    sys.exit("the symmetry in series() is that of two field periods")
curve, normal = series(curve), series(normal)
rbc, zbs = {}, {}
for m in range(mb + 1):
    for n in range(0 if m == 0 else -nb, nb + 1):
        weight = 1 if m == n == 0 else 2
        phase = m * theta[:, None] - n * nfp * zeta
        rbc[n, m], zbs[n, m] = weight * (x * np.cos(phase)).mean(), weight * (y * np.sin(phase)).mean()

with open("figure-eight.nml", "w") as f:
    f.write("! Figure-eight stellarator with two field periods, from the example axisNB_N2-12 of GVEC\n"
            "! (https://gitlab.mpcdf.mpg.de/gvec-group/gvec, Copyright (c) 2025 GVEC Contributors,\n"
            "! MIT licence), written by benchmarks/figure-eight/prepare.py\n&nested_input\n"
            f"  nfp = {nfp}, mpol = {mb}, ntor = {nb}, phiedge = 0.03141592654,\n"
            "  iota = 0.70, pressure = 100, -100,\n"
            f"  map_mpol = {MODES[0]}, map_ntor = {MODES[1]}, radial_elements = {ELEMENTS},\n")
    for name, table in zip(("curve_c", "curve_s", "normal_c", "normal_s"), (*curve, *normal)):
        for k in order[np.any(table != 0, axis=1)]:
            f.write(f"  {name}(:, {k}) = " + ", ".join(f"{v:.15e}" for v in table[k]) + "\n")
    for n, m in rbc:
        f.write(f"  rbc({n}, {m}) = {rbc[n, m]:.15e}, zbs({n}, {m}) = {zbs[n, m]:.15e}\n")
    f.write("/\n")

per = 2 * nmax + 1
t = 2 * np.pi / nfp * (np.arange(per * nfp) + 0.5) / per
tangent = unit(value(curve, t, slope=True))
binormal = unit(np.cross(tangent, value(normal, t)))
nt, nz = 2 * mb + 1, 2 * nb + 1
t2, z2 = 2 * np.pi * (np.arange(nt) + 0.5) / nt, 2 * np.pi / nfp * (np.arange(nz) + 0.5) / nz
with Dataset("fig8.nc", "w") as d:
    d.createVariable("NFP", "i8")[...] = nfp
    d.createVariable("VERSION", "i8")[...] = 310
    g = d.createGroup("axis")
    for name, size in (("vec", 3), ("one", per), ("all", per * nfp)):
        g.createDimension(name, size)
    g.createVariable("n_max", "i8")[...] = nmax
    g.createVariable("nzeta", "i8")[...] = per
    g.createVariable("zeta(:)", "f8", ("one",))[:] = t[:per]
    for name, q in (("xyz(::)", value(curve, t)), ("Nxyz(::)", np.cross(binormal, tangent)), ("Bxyz(::)", binormal)):
        g.createVariable(name, "f8", ("vec", "all"))[:] = q.T
    g = d.createGroup("boundary")
    g.createDimension("t", nt)
    g.createDimension("z", nz)
    for name, q in dict(m_max=mb, n_max=nb, lasym=0, ntheta=nt, nzeta=nz).items():
        g.createVariable(name, "i8")[...] = q
    g.createVariable("theta(:)", "f8", ("t",))[:] = t2
    g.createVariable("zeta(:)", "f8", ("z",))[:] = z2
    for name, table, wave in (("X(::)", rbc, np.cos), ("Y(::)", zbs, np.sin)):
        g.createVariable(name, "f8", ("t", "z"))[:] = sum(
            v * wave(m * t2[:, None] - n * nfp * z2) for (n, m), v in table.items())

text = (example / "parameter.ini").read_text().replace(source.name, "fig8.nc")
modes = f"(/ {MODES[0]}, {MODES[1]}/)"
for key, new in dict(sgrid_nElems=ELEMENTS, X1_mn_max=modes, X2_mn_max=modes, LA_mn_max=modes,
                     mn_nyq=f"(/{4 * MODES[0] + 1},{4 * MODES[1] + 1}/)", MaxIter=60000, logIter=500,
                     outputIter=60000, minimize_tol="2.0e-9", MinimizerType=10, start_dt=0.5,
                     pres_coefs="(/1.0,-1.0/)", pres_scale="100.").items():
    text, found = re.subn(rf"(?m)^(\s*{key}\s*)=[^!\n]*", rf"\g<1>= {new}", text)
    if found != 1:
        sys.exit(f"{key} occurs {found} times in parameter.ini")
Path("parameter.ini").write_text(text)
