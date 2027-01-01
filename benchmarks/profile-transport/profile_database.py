"""profile_transport against measured profiles of the public ITPA profile database.

    uv run --no-project --with numpy python profile_database.py download DATA_DIR
    uv run --no-project --with numpy python profile_database.py compare DATA_DIR PROFILE_TRANSPORT [mode_radii=4 ...] [only=AUG]

The releases of 1998 and 2008 may be used by anyone who cites Nucl. Fusion 40, 1955 (2000) and
Nucl. Fusion 48, 125001 (2008). Their server is gone, download takes the copies of the Internet
Archive. Geometry, density, sources, effective charge, q and the temperatures at rho = 0.8 come
from the database, all coefficients are the defaults of the program. Further arguments change its
input or select one discharge. fast=1 adds the fast ions of the beams to the discharges whose density
and pressure of them are in the database.
"""

import pathlib
import subprocess
import sys
import time

import numpy as np

from ufile import read_2d

ARCHIVE = "http://web.archive.org/web/20190312192124id_/http://tokamak-profiledb.ukaea.org.uk:80/"
NEW, OLD = "PR08/itpa_pr08/", "PUB98/iterprofiledatabase1998/"
# Label, file, time [s] (None: the only or last one), field [T], effective charge where it has no
# profile. The last three come from the 0-D files, the field of 118446 from q and BPOL.
DISCHARGES = [
    ("AUG 6136 H-mode", NEW + "aug/6136/pr08_aug_6136_2d.dat", None, 2.50, 2.5),
    ("DIII-D 82188 H-mode", OLD + "d3d/82188/pr98_d3d_82188_2d.dat", None, 1.57, None),
    ("DIII-D 118446 hybrid", NEW + "d3d/118446/pr08_d3d_118446_2d.dat", None, 1.67, None),
    ("JET 40542 hot ions", NEW + "jet/40542/pr08_jet_40542_2d.dat", 7.39, 3.571, None),
    ("JT-60U 21810 L-mode", NEW + "jt60u/21810/pr08_jt60u_21810_2d.dat", None, 4.008, 2.5),
    ("TFTR 74897 H-mode", OLD + "tftr/74897/pr98_tftr_74897_2d.dat", 3.08, 4.807, None),
    ("TFTR 102257 supershot", OLD + "tftr/102257/pr98_tftr_102257_2d.dat", 3.27, 4.910, None),
]
EDGE, CELLS, WINDOW = 0.8, 80, 0.05
MU0 = 4e-7 * np.pi


def download(out):
    import urllib.request

    out.mkdir(parents=True, exist_ok=True)
    for _, path, *_ in DISCHARGES:
        target = out / path.rsplit("/", 1)[1]
        if not target.exists():
            request = urllib.request.Request(ARCHIVE + path, headers={"User-Agent": "Mozilla/5.0"})
            target.write_bytes(urllib.request.urlopen(request, timeout=600).read())
            time.sleep(6)  # The archive refuses faster requests


class Discharge:
    def __init__(self, path, at):
        self.signals = read_2d(path)
        self.at = at

    def __call__(self, name, rho, default=None):
        if name not in self.signals:
            if default is None:
                raise KeyError(name)
            return np.full(len(rho), default)
        x, t, values = self.signals[name]
        chosen = abs(t - (t[-1] if self.at is None else self.at)) <= (0 if self.at is None else WINDOW)
        return np.interp(rho, x, values[chosen].mean(0))


def fast_ions(d, zeff, rho):
    """Density [m^-3], parallel and perpendicular pressure [Pa] of the fast deuterium. None without them in the
    database."""
    zero = np.zeros(len(rho))
    density = d("NFAST" if "NFAST" in d.signals else "NFAST1", rho, zero)
    if "UBPAR" in d.signals:
        # Energy densities <m v_par^2 f/2> and <m v_perp^2 f/2>
        parallel, perpendicular = 2 * d("UBPAR", rho), d("UBPRP", rho)
    elif "PRES" in d.signals:
        # Total pressure less that of the electrons and the thermal ions, deuterium and carbon
        ions = d("NE", rho) * (1 - 5 * (zeff - 1) / 30) - density
        parallel = d("PRES", rho) - 1.602176634e-19 * (d("NE", rho) * d("TE", rho) + ions * d("TI", rho))
        parallel = perpendicular = np.maximum(parallel, 1.602176634e-19 * density * d("TI", rho))
    else:
        return None
    return density, parallel, perpendicular


def fast_table(rows, edges, path):
    """Table of fast_ion_write. The power of the fast ions is part of the heating already."""
    np.savetxt(path, np.column_stack([edges[:-1], edges[1:], *[0 * edges[1:]] * 5, *rows]), delimiter=",", fmt="%.8e")


def compare(data, program, changes):
    program = str(pathlib.Path(program).resolve())
    only = changes.pop("only", "")
    fast = int(changes.pop("fast", 0))
    work = data / f"runs{only}"
    work.mkdir(exist_ok=True)
    points = [0.2, 0.3, 0.4, 0.5, 0.6]
    ratios = {"TE": [], "TI": []}
    print("Temperature of the model over the measured one, predicted relative error at rho = 0.2")
    print(f"{'discharge':22}      {'  '.join(f'rho {x:.1f}' for x in points)}  error  power [MW]")
    for label, path, at, field, charge in DISCHARGES:
        if only not in label:
            continue
        d = Discharge(data / path.rsplit("/", 1)[1], at)
        rho = np.linspace(0.02, 1, 50)
        # V/rho^2 is smooth, its derivative gives V'
        x = d.signals["VOLUME"][0]
        x = x[x > 0.1]
        fit = np.polynomial.Polynomial.fit(x, d("VOLUME", x) / x**2, 4)
        slope = 2 * rho * fit(rho) + rho**2 * fit.deriv()(rho)
        major = float(np.mean(d("RMAJOR", rho[-5:])))
        if "Q" in d.signals:
            q = d("Q", rho)
        else:
            # Ampere: mu0 I = V' <|grad rho|^2> Psi'/(4 pi^2 R^2), q = B V'/(2 pi R Psi')
            current = np.cumsum(d("CURTOT", rho) * slope) * (rho[1] - rho[0]) / (2 * np.pi * major)
            q = field * slope**2 * d("GRHO2", rho) / (8 * np.pi**3 * major**3 * MU0 * current)
        zero = np.zeros(len(rho))
        heat = {side: sum(d(name + side, rho, zero) for name in ("QNBI", "QICRH", "QFUS"))
                - d(f"DW{side}R", rho, zero) for side in "EI"}
        # Measured rotation, used by the linear modes only
        rotation = next((d(name, rho) for name in ("VROT", "VROTM", "VROTXP") if name in d.signals), zero)
        np.savetxt(work / "table.txt", np.column_stack([
            rho, slope, d("GRHO2", rho), d("RMINOR", rho), q, d("NE", rho),
            heat["E"] + d("QOHM", rho, zero), heat["I"], d("QRAD", rho, zero), zero, rotation]), fmt="%.8e")
        measured = {name: lambda r, name=name: d(name if name in d.signals else "TE", r)
                    for name in ratios}
        edge = {name: float(measured[name](np.array([EDGE]))[0]) for name in ratios}
        inside = rho < EDGE
        settings = {
            "major": major, "field": field, "edge": EDGE, "cells": CELLS,
            "edge_te": edge["TE"], "edge_ti": edge["TI"], "centre": 3e3,
            "model%mass": 2, "model%zeff": charge or float(np.mean(d("ZEFFR", rho)[inside])),
            "model%bremsstrahlung": 0,
        } | changes
        if fast:
            edges = np.linspace(0, 1, 51)
            rows = fast_ions(d, settings["model%zeff"], (edges[1:] + edges[:-1]) / 2)
            if rows is None:
                continue
            fast_table(rows, edges, work / "fast.csv")
            settings["fast_ions"] = "'fast.csv'"
        (work / "input.nml").write_text("&profiles table = 'table.txt'" + "".join(
            f"\n  {k} = {v}" for k, v in settings.items()) + "\n/\n")
        run = subprocess.run([program, "input.nml"], cwd=work, capture_output=True, text=True)
        if run.returncode != 0:
            print(f"{label:22} ", *[v for v in run.stderr.splitlines() if v.startswith("profile_transport:")], flush=True)
            continue
        text = run.stdout
        ours = np.array([[float(v) for v in line.split()]
                         for line in text.split("\n\n")[0].splitlines()[1:]])
        power = float(next(v for v in text.splitlines() if v.startswith("heating power")).split()[2])
        for column, name in ((1, "TE"), (2, "TI")):
            if name not in d.signals:
                continue
            ratio = np.interp(points, ours[:, 0], ours[:, column]) / measured[name](np.array(points))
            error = np.hypot(*(np.interp(0.2, ours[:, 0], ours[:, c]) for c in
                               ((5, 6) if name == "TE" else (8, 9))))
            ratios[name].append(ratio)
            print(f"{label:22} {name}   {'     '.join(f'{r:.2f}' for r in ratio)}   {error:.2f}"
                  f"   {power / 1e6:.1f}")
    for name, values in ratios.items():
        if not values:
            continue
        values = np.atleast_2d(np.array(values))
        middle = np.log(values[:, 2])
        print(f"{name} at rho = 0.4: median {np.median(values[:, 2]):.2f}, range "
              f"{values[:, 2].min():.2f} to {values[:, 2].max():.2f}, mean of the logarithm "
              f"{middle.mean():+.2f}, its root mean square {np.sqrt(np.mean(middle**2)):.2f}, "
              f"{len(values)} discharges")


if __name__ == "__main__":
    if sys.argv[1] == "download":
        download(pathlib.Path(sys.argv[2]))
    else:
        compare(pathlib.Path(sys.argv[2]), sys.argv[3], dict(a.split("=") for a in sys.argv[4:]))
