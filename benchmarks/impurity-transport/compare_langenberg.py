"""D and v of Si12+ and W44+ in W7-X against SFINCS and DKES of Langenberg et al. (2020), Fig. 4.

python compare_langenberg.py wout_w7x_standardConfig.nc [DIRECTORY [RHO...]]

The vacuum equilibrium of the standard configuration comes from SFINCS (BSD 2-Clause), equilibria/,
and is scaled to 2.5 T on the axis here (needs netCDF4). Plasma: langenberg_2020.csv, hydrogen. Runs
build/neoclassical_surfaces, or the program in NEOCLASSICAL_SURFACES, 3 min per surface on 6 cores.
"""

import csv
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import netCDF4
import numpy as np

here = Path(__file__).resolve().parent
program = os.environ.get(
    "NEOCLASSICAL_SURFACES", str(here.parents[1] / "build/neoclassical_surfaces")
)
work = Path(sys.argv[2] if len(sys.argv) > 2 else "langenberg")
radii = [float(x) for x in sys.argv[3:]] or [0.2, 0.3, 0.4, 0.5, 0.7, 0.8, 0.9]
FIELD = 2.5
LINEAR = (
    "bmnc",
    "bsubumnc",
    "bsubvmnc",
    "bsubsmns",
    "bsupumnc",
    "bsupvmnc",
    "phi",
    "phipf",
    "phips",
    "chi",
    "chipf",
    "buco",
    "bvco",
    "b0",
    "volavgB",
    "rbtor",
    "rbtor0",
    "ctor",
    "jcuru",
    "jcurv",
)

curves = defaultdict(list)
for row in csv.DictReader(open(here / "langenberg_2020.csv")):
    curves[row["curve"]].append((float(row["rho"]), float(row["value"])))
curves = {k: np.array(v).T for k, v in curves.items()}


def at(name, rho):
    """Value and slope in rho from a parabola through the five nearest points"""
    x, y = curves[name]
    near = np.argsort(abs(x - rho))[:5]
    p = np.polyfit(x[near] - rho, y[near], 2)
    return p[2], p[1]


work.mkdir(exist_ok=True)
shutil.copy(sys.argv[1], work / "wout_scaled.nc")
with netCDF4.Dataset(work / "wout_scaled.nc", "a") as f:
    scale, minor = FIELD / abs(float(f["b0"][...])), float(f["Aminor_p"][...])
    for name in LINEAR:
        if name in f.variables:
            f[name][...] = f[name][...] * scale

print("rho  species  D [1e-3 m^2/s]: MILCA SFINCS DKES   v [m/s]: MILCA SFINCS DKES")
for rho in radii:

    def series(name, unit, density=None):
        """Coefficients of 1 and s with the value and slope at rho"""
        value, slope = at(name, rho)
        return f"{(value - slope * rho / 2) * unit:.8g}, {slope / (2 * rho) * unit:.8g}"

    # The field changes its root between 0.59 and 0.64, no slope is needed
    field = np.interp(rho, *curves["electric_field_kV_m"]) * 1e3
    (work / "input.nml").write_text(f"""&neoclassical
  equilibrium = 'wout_scaled.nc', s = {rho**2:.8g}
  density = {series("density_1e19", 1e19)}
  electron_temperature = {series("electron_temperature_keV", 1e3)}
  ion_temperature = {series("ion_temperature_keV", 1e3)}
  options%mass = 1.008, options%ntheta = 15, options%nzeta = 21, options%legendre = 32
  options%potential = 0, {-field * minor / (2 * rho):.8g}
  impurity_charge = 12, 44, impurity_mass = 28.085, 183.84, classical = T
/
""")
    out = subprocess.run(
        [program, "input.nml"], cwd=work, capture_output=True, text=True, check=True
    ).stdout
    rows = [line.split() for line in out[out.index("impurity") :].splitlines()[1:] if line.strip()]
    for name, row in zip(("silicon", "tungsten"), rows):
        d, v = float(row[2]) * minor**2 * 1e3, float(row[3]) * minor
        published = [
            np.interp(rho, *curves[f"{q}_{name}_{c}"]) for q in "Dv" for c in ("sfincs", "dkes")
        ]
        print(
            f"{rho:.2f} {name:9s} {d:7.3f} {1e3 * published[0]:7.3f} {1e3 * published[1]:7.3f}   "
            f"{v:8.4f} {published[2]:8.4f} {published[3]:8.4f}",
            flush=True,
        )
