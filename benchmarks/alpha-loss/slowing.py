"""Energy lost with fusion alpha particles until they are slowed down, ARIES-CS (README.md).

Usage: slowing.py BUILD WOUT WORK [DENSITY_FACTOR [MARKERS [SIMPLE.X]]], with SIMPLE.X also the loss of SIMPLE.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

DENSITY, TEMPERATURE = 4.01e20, 6.55e3  # mean ion density [m^-3], density-weighted temperature [eV]


def reactivity(t):
    """D-T, T in keV, up to a factor (Bosch and Hale 1992, Eqs. 12 to 14, Table VII)."""
    c = [1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35e-2, -1.0675e-4, 1.366e-5]
    theta = t / (1 - t * (c[1] + t * (c[3] + t * c[5])) / (1 + t * (c[2] + t * (c[4] + t * c[6]))))
    xi = (34.3827**2 / (4 * theta)) ** (1 / 3)
    return theta * np.sqrt(xi / t**3) * np.exp(-3 * xi)


def complete(path):
    """Major and minor radius and the axis, which SIMPLE reads and the files of MILCA lack."""
    e = Dataset(path, "a")
    e.set_auto_mask(False)
    if "Rmajor_p" in e.variables:
        return
    xm, xn, rm, zm, nfp = (np.asarray(e[k][()]) for k in ("xm", "xn", "rmnc", "zmns", "nfp"))
    u, v = np.meshgrid(np.arange(256) * 2 * np.pi / 256, np.arange(64) * 2 * np.pi / 64 / nfp, indexing="ij")
    c = np.cos(u[..., None] * xm - v[..., None] * xn)
    r, z_u = c @ rm[-1], (c * xm) @ zm[-1]
    area, moment = (abs((r**k * z_u).sum(0).mean()) * 2 * np.pi / 256 for k in (1, 2))
    axis = xm == 0
    n = np.rint(xn[axis] / nfp).astype(int)
    e.createDimension("n_tor", abs(n).max() + 1)
    r_axis, z_axis = np.zeros((2, abs(n).max() + 1))
    np.add.at(r_axis, abs(n), rm[0][axis])
    np.add.at(z_axis, abs(n), zm[0][axis] * np.where(n < 0, -1, 1))
    e.createVariable("Rmajor_p", "f8")[...] = moment / (2 * area)
    e.createVariable("Aminor_p", "f8")[...] = np.sqrt(area / np.pi)
    e.createVariable("raxis_cc", "f8", ("n_tor",))[:] = r_axis
    e.createVariable("zaxis_cs", "f8", ("n_tor",))[:] = z_axis
    e.close()


def simple(program, s, t, n):
    """The same plasma in SIMPLE, all markers followed, also the passing ones, in the canonical flux
    coordinates, which keep the radial covariant component of B."""
    shutil.copy(wout, work / "wout.nc")
    complete(work / "wout.nc")
    (work / "plasma.dat").write_text(f"{len(s)}\n" + "".join(
        f"{x:.8e} {y:.8e} {y:.8e} {y:.8e} {m / 2:.8e} {m / 2:.8e}\n" for x, y, m in zip(s, t, n)))
    (work / "simple.in").write_text(
        f"&config\nfield_input = 'wout.nc'\ninteg_coords = 'flux'\nstart = 'fusion'\nnum_surf = 0\n"
        f"ntestpart = {markers}\ntrace_time = 0.5d0\ncontr_pp = -1d30\n"
        "collisions = .true.\nthermal_stop_factor = 1.5d0\n"
        "allow_poor_equilibrium = .true.\npoor_equilibrium_reason = 'comparison of two orbit codes in one file'\n/\n"
        "&profiles\nprofile_file = 'plasma.dat'\n/\n")
    subprocess.run([Path(program).resolve(), "simple.in"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    e = Dataset(work / "results.nc")
    e.set_auto_mask(False)
    time, energy, at = e["times_lost"][:], e["zend"][:, 3] ** 2, e["zstart"][:, 0]
    # SIMPLE draws the births from the fusion rate of the plasma
    weight = births(at) / (np.interp(at, s, n) ** 2 * reactivity(np.interp(at, s, t) / 1e3))
    weight /= weight.sum()
    for limit in (1e-4, 1e-3, 1e-2, 1):
        out = (time < 0.4995) & (time <= limit)
        value = np.array([out, out * energy])
        mean = value @ weight
        error = np.sqrt(((value - mean[:, None]) ** 2) @ weight**2)
        print(f"SIMPLE,{factor},{limit:.2E},{mean[0]:.5f},{error[0]:.5f},{mean[1]:.5f},{error[1]:.5f},")


build, wout, work = (Path(a).resolve() for a in sys.argv[1:4])
factor = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
markers = int(sys.argv[5]) if len(sys.argv) > 5 else 4000
work.mkdir(parents=True, exist_ok=True)
# the profiles of the parametric study of Ku et al.: density and temperature 1 - (r/a)^2, births
# (1 - r/a)^8
s = np.linspace(0, 1, 21)
shape = np.maximum(1 - s, 0.01)
n = 2 * DENSITY * factor * shape
t = 1.5 * TEMPERATURE * shape


def births(x):
    return (1 - np.sqrt(x)) ** 8


r = np.linspace(0, 1, 101)
rows = {"density": 2 * DENSITY * factor * np.maximum(1 - r**2, 0.01),
        "temperature": 1.5 * TEMPERATURE * np.maximum(1 - r**2, 0.01), "births": births(r**2)}
(work / "alpha.nml").write_text(
    f"&alpha equilibrium = '{wout}', control%markers = {markers}\n"
    + "".join(f"  {name} = {', '.join(f'{v:.6e}' for v in row)}\n" for name, row in rows.items()) + "/\n")
print("code,density_factor,time_s,lost,error,energy_lost,error,slowed_down", flush=True)
run = subprocess.run([f"{build}/alpha_orbits", "alpha.nml"], cwd=work, check=True, text=True, stdout=subprocess.PIPE)
for line in run.stdout.splitlines()[1:]:
    print(f"MILCA,{factor},{line.strip()}", flush=True)
if len(sys.argv) > 6:
    simple(sys.argv[6], s, t, n)
