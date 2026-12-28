"""Energy lost with fusion alpha particles until they are slowed down, ARIES-CS (README.md).

Usage: slowing.py BUILD WOUT WORK [DENSITY_FACTOR [MARKERS]]
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vmec_grid import Vmec

DENSITY, TEMPERATURE = 4.01e20, 6.55e3  # mean ion density [m^-3], density-weighted temperature [eV]


def reactivity(t):
    """D-T, T in keV, up to a factor (Bosch and Hale 1992, Eqs. 12 to 14, Table VII)."""
    c = [1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35e-2, -1.0675e-4, 1.366e-5]
    theta = t / (1 - t * (c[1] + t * (c[3] + t * c[5])) / (1 + t * (c[2] + t * (c[4] + t * c[6]))))
    xi = (34.3827**2 / (4 * theta)) ** (1 / 3)
    return theta * np.sqrt(xi / t**3) * np.exp(-3 * xi)


build, wout, work = (Path(a).resolve() for a in sys.argv[1:4])
factor = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
markers = int(sys.argv[5]) if len(sys.argv) > 5 else 4000
work.mkdir(parents=True, exist_ok=True)
equilibrium = Vmec(wout)
equilibrium.write_field(work / "field.bin", (112, 64, 128), label=True)
equilibrium.write_wall(work / "wall.bin")

# flat density, temperature with the shape of the pressure
d = Dataset(wout)
d.set_auto_mask(False)
s = np.linspace(0, 1, 21)
p = np.interp(s, np.linspace(0, 1, len(d["presf"][:])), d["presf"][:])
volume = np.array([equilibrium.surface_points(max(x, 1e-3), 32, 32)[1].sum() for x in s])
t = np.maximum(p, 0.02 * p[0])
t *= TEMPERATURE / np.average(t, weights=volume)

centres = (np.arange(40) + 0.5) / 40
points, shares = [], []
for c in centres:
    x, share = equilibrium.surface_points(c, 32, 32)
    points.append(x)
    shares.append(share * reactivity(np.interp(c, s, t) / 1e3))
points, shares = np.concatenate(points), np.concatenate(shares)
with open(work / "births.bin", "wb") as out:
    np.array([len(points)], "i4").tofile(out)
    points.tofile(out)
    (shares / shares.sum()).tofile(out)
n = np.full(21, DENSITY * factor)
print("density_factor,time_s,lost,error,energy_lost,error,slowed_down,left,out_of_the_grid", flush=True)
run = subprocess.run([f"{build}/benchmark_alpha_slowing"], cwd=work, check=True, text=True, stdout=subprocess.PIPE,
                     input=f"&plasma density={','.join(f'{v:.6e}' for v in n)}, "
                           f"temperature={','.join(f'{v:.6e}' for v in t)}, "
                           f"times=1e-4,1e-3,1e-2,1, markers={markers} /\n")
for line in run.stdout.splitlines():
    print(f"{factor},{line.strip()}")
