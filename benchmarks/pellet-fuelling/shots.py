"""Measured rise of the density after five pellets in DIII-D and JET against pellet_fuelling.

The data come with PAM (github.com/gafusion/PAM, Apache-2.0). Usage:
  git clone https://github.com/gafusion/PAM DIR
  git -C DIR checkout 2879ad510b6e95a360a352c5b3cbd87fc018debd
  uv run --no-project --with numpy,scipy,freeqdsk,f90nml python -I shots.py PROGRAM DIR WORK
"""
import re
import subprocess
import sys
from pathlib import Path

import f90nml
import numpy as np
from freeqdsk import geqdsk
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import RectBivariateSpline

SHOTS = {
    "DIII-D_98796_lfs": ("g098796.02500", "lfs.txt"),
    "DIII-D_98796_hfs45": ("g098796.02500", "hfs.txt"),
    "DIII-D_99470_hfs45": ("g099470.01997", "exp_data.py"),
    "JET_Lmode_lfs": ("geqdsk_jet", "exp_data.txt"),
    "JET_hmode_lfs": ("geqdsk_jet", "exp_data.txt"),
}


def numbers(text, key):
    """Fortran list of key, repeat counts written out."""
    line = re.search(key + r" = ([^\n]*)", text)[1]
    return [float(v) for v in re.sub(r"(\d+)\*(\S+)", lambda m: (m[2] + " ") * int(m[1]), line).split()]


def label(file):
    """Root of the toroidal flux as a function of R and Z."""
    with open(file) as f:
        g = geqdsk.read(f)
    r = np.linspace(g.rleft, g.rleft + g.rdim, g.nx)
    z = np.linspace(g.zmid - g.zdim / 2, g.zmid + g.zdim / 2, g.ny)
    psi = RectBivariateSpline(r, z, (g.psi - g.simagx) / (g.sibdry - g.simagx))
    x = np.linspace(0, 1, len(g.qpsi))
    flux = cumulative_trapezoid(abs(g.qpsi), x, initial=0)
    return lambda R, Z: np.interp(psi(R, Z, grid=False), x, np.sqrt(flux / flux[-1])), g


def run(program, work, name, folder, x=0.0):
    text = (folder / "pam.in").read_text().split("&pellet1")[1]
    e = f90nml.read(folder / "pam.in")["equilibrium"]
    start, v = numbers(text, "position"), numbers(text, "velocity")
    speed = float(np.hypot(*v[:2]))
    end = [start[i] + v[i] / speed for i in (0, 1)]
    config = {"pellets": {
        "equilibrium": SHOTS[name][0], "launch": [start[0], start[1], 0.0],
        "target": [*end, 0.0], "fuel": "D", "radius": numbers(text, "thickness")[0] * 1e-2,
        "speed": speed, "rho": e["rho"], "density": [1e20 * n for n in e["ne"]],
        "temperature": [1e3 * t for t in e["te"]], "field_exponent": x}}
    config["pellets"]["rho"][0], config["pellets"]["rho"][-1] = 0.0, 1.0
    out = work / f"{name}.nml"
    f90nml.write(config, out, force=True)
    (work / SHOTS[name][0]).write_bytes((folder / SHOTS[name][0]).read_bytes())
    log = subprocess.run([program, out.name], cwd=work, capture_output=True, text=True, check=True).stdout
    table = np.array([[float(c) for c in line.split()] for line in log.splitlines()
                      if re.match(r" *[01]\.\d{3} ", line)])
    line = {l[:20].strip(): [float(c) for c in l[20:].split()] for l in log.splitlines()
            if l[0] not in "# "}
    return table, line


def main():
    program, data, work = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]), Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    print("mean rho of the source, model with 0, 1/2, 1, 2 displacements\n"
          f"{'shot':20s} {'depth/m':>7s} {'rho_end':>7s} {'shift/m':>7s} {'0':>6s} {'1/2':>6s} {'1':>6s} {'2':>6s} "
          f"{'measured':>8s} {'factor':>6s}   atoms: pellet, measured rise, its part, efficiency 0, 1/2, 1, 2")
    for name, (gfile, rise) in SHOTS.items():
        folder = data / "pam_validation" / name
        table, line = run(program, work, name, folder)
        edge, volume = table[:, 0], table[:, 1]
        rho = edge - np.diff(edge, prepend=0) / 2
        # No atom in the plasma counts as rho = 1
        mean = [np.sum(rho * volume * s) / np.sum(volume * s) if s.any() else 1.0 for s in table[:, 2:6].T]
        points = np.loadtxt(folder / rise, skiprows=1)
        if name.startswith("JET"):  # major radius on the midplane instead of rho
            find, g = label(folder / gfile)
            points = points[points[:, 0] > g.rmagx]
            points[:, 0] = find(points[:, 0], np.full(len(points), g.zmagx))
        points = points[np.argsort(points[:, 0])]
        dn = np.interp(rho, points[:, 0], points[:, 1], left=0, right=0)
        measured = np.sum(rho * volume * dn) / np.sum(volume * dn)
        factor = np.interp(measured, *zip(*sorted(zip(mean, (0, 0.5, 1, 2)))))
        atoms = np.sum(volume * table[:, 2]) / line["fuelling efficiency"][0]
        print(f"{name:20s} {line['penetration [m]'][0]:7.3f} {line['rho at the end'][0]:7.3f} "
              f"{line['displacement [m]'][2]:7.3f} " + " ".join(f"{m:6.3f}" for m in mean) + f" {measured:8.3f} "
              f"{factor:6.2f}   {atoms:.2e} {np.sum(volume * dn) * 1e19:.2e} "
              f"{np.sum(volume * dn) * 1e19 / atoms:.2f}  "
              + " ".join(f"{e:.2f}" for e in line["fuelling efficiency"]))


main()
