"""Field of benchmarks/fast-orbits/w7x_field.py from a wout file, against what every such field has to fulfil.

Usage: check_w7x_field.py FOLDER_OF_W7X_FIELD WORK

The file is synthetic, with surfaces, stream function and fluxes as plain formulas. On the cylindrical grid the field is free of
divergence, lies in the surfaces s, carries the toroidal flux of the file, and its lines turn with the iota of the file. None of
these uses the formulas of the field. The tables of losses are checked with two made-up runs.
"""
import contextlib
import io
import sys
from pathlib import Path

import h5py
import numpy as np
from netCDF4 import Dataset
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, sys.argv[1])
import w7x_field as tool

work = Path(sys.argv[2])
FLUX, IOTA, SURFACES = -2.0, (0.9, 0.1), 201  # of the whole plasma [Wb], on the axis and its rise to the edge


def wout(path, ripple):
    """m, n, R, Z and lambda over the root of s, or s for the axis and lambda."""
    modes = [(0, 0), (0, 5), (1, 0), (1, 5), (1, -5)]
    s = np.linspace(0, 1, SURFACES)
    rho, half, one = np.sqrt(s), s - 0.5 / (SURFACES - 1), np.ones(SURFACES)
    r = np.stack([5.5 - 0.05 * s, 0.2 * ripple * one, 0.5 * rho, 0.08 * ripple * rho, 0 * s], 1)
    z = np.stack([0 * s, -0.15 * ripple * one, 0.6 * rho, -0.06 * ripple * rho, 0 * s], 1)
    lam = np.stack([0 * s, 0.03 * ripple * half, 0.2 * half, 0.05 * ripple * half, 0.02 * ripple * half], 1)
    with Dataset(path, "w") as file:
        file.createDimension("radius", SURFACES)
        file.createDimension("mode", len(modes))
        for name, value in (("xm", [m for m, _ in modes]), ("xn", [n for _, n in modes])):
            file.createVariable(name, "f8", ("mode",))[:] = value
        for name, value in (("rmnc", r), ("zmns", z), ("lmns", lam)):
            file.createVariable(name, "f8", ("radius", "mode"))[:] = value
        for name, value in (("phi", FLUX * s), ("iotaf", IOTA[0] + IOTA[1] * s)):
            file.createVariable(name, "f8", ("radius",))[:] = value
    return tool.File(path)


def check(what, found, limit):
    print(f"{what}: {found:.2e}, limit {limit:.0e}")
    if not found < limit:
        sys.exit(what)


r, z = np.linspace(*tool.BOX[:2], tool.NODES[0]), np.linspace(*tool.BOX[2:], tool.NODES[2])
cell = (r[1] - r[0]) * (z[1] - z[0])
file, angle = wout(work / "wout_ripple.nc", 1.0), 0.13
before, (b, _), after = (file.cut(angle + k * 1e-3) for k in (-1, 0, 1))
inside = (b[..., 3] > 0.05) & (b[..., 3] < 0.9)
size = np.linalg.norm(b[..., :3], axis=-1)
slope = [np.gradient(b[..., 3], r, axis=0), (after[0] - before[0])[..., 3] / 2e-3 / r[:, None], np.gradient(b[..., 3], z, axis=1)]
along = sum(b[..., i] * slope[i] for i in range(3))[inside] / size[inside] / np.linalg.norm(slope, axis=0)[inside]
check("field through the surfaces", np.sqrt((along**2).mean()), 3e-4)
divergence = np.gradient(r[:, None] * b[..., 0], r, axis=0) / r[:, None] + (after[0] - before[0])[..., 1] / 2e-3 / r[:, None] + np.gradient(b[..., 2], z, axis=1)
check("divergence times the minor radius over the field", 0.5 * np.sqrt(((divergence / size)[inside]**2).mean()), 2e-4)
check("toroidal flux", abs(abs(b[..., 1][b[..., 3] < 0.9].sum() * cell / FLUX) / 0.9 - 1), 3e-3)

b, _ = wout(work / "wout_round.nc", 0.0).cut(0.0)
at = RegularGridInterpolator((r, z), b)


def line(_, x):
    br, bp, bz, _ = at(x[:2])[0]
    return [x[0] * br / bp, x[0] * bz / bp]


start, turns = np.array([5.5 + 0.5 * np.sqrt(0.5), 0.0]), 8
way = solve_ivp(line, (0, 2 * np.pi * turns), start, rtol=1e-8, max_step=0.05).y
turned = abs(np.unwrap(np.arctan2(way[1], way[0] - 5.48))[[0, -1]] @ [-1, 1]) / 2 / np.pi
s = at(start)[0][3]
check("turns of a field line", abs(turned / turns / (IOTA[0] + IOTA[1] * s) - 1), 1e-2)

# four markers of 1 to 4 ions, one lost in both codes, one in MILCA only, one in one of two runs of ASCOT5, with half of their energy
speed, mass = 2e6, 1.008 * tool.U
with open(work / "births.csv", "w") as out:
    out.write("#\n" * 4 + "".join(f"5.5,0,0,{speed},0,0,{weight}\n" for weight in (1, 2, 3, 4)))
with open(work / "ends.csv", "w") as out:
    out.write("kind,time_s,energy_J\n" + "".join(f"{k},{t},{mass * speed**2 / 4}\n" for k, t in ((3, 1e-4), (3, 1e-2), (1, 1), (1, 1))))
for run, last in enumerate((tool.LOST, 1)):
    with h5py.File(work / f"run{run}.h5", "w") as out:
        end = out.create_group("results/run_1/endstate")
        # the order of the ions is that of the identities, half of the energy along the field
        new = dict(ids=[2, 1, 4, 3], endcond=[1, 8, 1, last], mileage=[1, 1e-4, 1, 1e-3], ppar=np.full(4, mass * speed / 2), mass=np.full(4, 1.008),
                   mu=np.full(4, mass * speed**2 / 8 / 2 / tool.QE), br=np.zeros(4), bphi=np.full(4, -2.0), bz=np.zeros(4))
        for name, value in new.items():
            end[name] = value
with contextlib.redirect_stdout(io.StringIO()) as text:
    tool.table(work, str(work / "ends.csv"), f"{work}/run0.h5,{work}/run1.h5", [1e-3, np.inf])
rows = [[float(a) for a in row.split(",")[2:]] for row in text.getvalue().splitlines()[1:]]
share = np.array([[0.1, 0.25, -0.15], [0.05, 0.125, -0.075], [0.3, 0.25, 0.05], [0.15, 0.125, 0.025]])
check("shares lost", abs(np.array(rows)[:, :3] - share).max(), 1e-5)
