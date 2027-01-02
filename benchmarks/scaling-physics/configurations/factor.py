"""Confinement of stellarators calculated from the field lines against measured levels (../protocol.md, section 4).

Usage: factor.py PROFILE_TRANSPORT EQUILIBRIA [MODES]. EQUILIBRIA: directory with the wout files of lhd_axis.py and
boundary.py. The same density, power and edge temperature in all three positions of the LHD axis, so that
only the geometry differs. Turbulence: fits to gyrokinetic runs by averages along field lines (docs/profile-transport.md, P10 to P12).
MODES: directory for linear gyrokinetic modes instead, without ripple and for one setting. Without stell-NAME.txt there, its input
modes-NAME.nml is written for a run of minutes, else that output is read.
"""
import re
import subprocess
import sys
from math import lgamma
from pathlib import Path

import netCDF4
import numpy as np

program, folder = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
# LHD, markers in the vector graphics of Yamada et al. 2004, 67, 36 and 16 points: geometric mean of the effective ripple, mean of
# ln(measured/ISS04) and its standard error
LHD = {"3.60": (0.052, -0.166, 0.020), "3.75": (0.121, -0.483, 0.015), "3.90": (0.253, -0.785, 0.026)}
modes = Path(sys.argv[3]).resolve() if len(sys.argv) > 3 else None
# Density [1e19 m^-3], power [MW], temperature at the edge [eV]
SETTINGS = [(3, 5, 300)] if modes else [(3, 5, 200), (3, 5, 400), (2, 2.5, 300), (5, 10, 300)]
# Measured over ISS95, docs/scaling-laws.md#stellarators
OTHERS = {"w7x": ((5, 5, 300), 0.009, 1.17), "atf": ((5, 1, 100), 0.0, 0.70), "hsx": ((2, 0.1, 100), 0.005, 0.73)}


def laws(a, r, p, n, b, iota):
    """ln of ISS04 and ISS95 without factor."""
    return (np.log(0.134 * a**2.28 * r**0.64 * p**-0.61 * n**0.54 * b**0.84 * iota**0.41),
            np.log(0.079 * a**2.21 * r**0.65 * p**-0.59 * n**0.51 * b**0.83 * iota**0.4))


def calculated(name, n, p, edge, effective):
    """ln of the calculated time over ISS04 and ISS95."""
    wout = folder / f"wout_{name}.nc"
    with netCDF4.Dataset(wout) as d:
        iota = np.abs(d["iotaf"][:])
        size = [float(d[k][...]) for k in ("Aminor_p", "Rmajor_p", "volavgB")]
    deck = (modes or folder) / (f"modes-{name}.nml" if modes else "deck.nml")
    deck.write_text(f"""&profiles
  equilibrium = '{wout}', edge = 0.9, line_turbulence = {'F' if modes else 'T'}, cells = 60
  density = {1.1 * n}e19, {-0.3 * n}e19
  power_e = {p / 2}e6, power_i = {p / 2}e6, width_e = 0.5, width_i = 0.5
  edge_te = {edge}, edge_ti = {edge}, centre = {5 * edge}
  model%mass = 1, model%ripple = {effective**1.5}, model%harmonic = 0.7
  mode_radii = {4 if modes else 0}, mode_tolerance = 0.02 /
""")
    if modes:
        result = modes / f"stell-{name}.txt"
        text = result.read_text() if result.exists() else ""
    else:
        text = subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout
    found = re.search(r"tau_thermal\s+(\S+)", text)
    tau = float(found.group(1)) if found else np.nan
    law = laws(size[0], size[1], p, n, size[2], iota[round(4 / 9 * (len(iota) - 1))])
    return np.log(tau) - np.array(law)


def density(distance, width, freedom):
    """ln of the Student distribution."""
    return (lgamma((freedom + 1) / 2) - lgamma(freedom / 2) - 0.5 * np.log(freedom * np.pi) - np.log(width)
            - (freedom + 1) / 2 * np.log1p((distance / width) ** 2 / freedom))


def line(x, y):
    """Slope, its standard error and the scatter of a straight line, two degrees of freedom less than points."""
    dx = x - x.mean()
    slope = dx @ y / (dx @ dx)
    rest = y - y.mean() - slope * dx
    scatter = (rest @ rest / (len(x) - 2)) ** 0.5
    return slope, scatter / (dx @ dx) ** 0.5, scatter


def left_out(x, y, inside, error, out, factor):
    """Distance, width and ln density of the device `out` predicted from the others, with or without the factor.
    The exponent is that inside LHD, without LHD that between the others."""
    keep = np.arange(len(x)) != out
    dx = x[out] - x[keep].mean()
    if factor and out == 0:
        slope, error, scatter = line(x[keep], y[keep])
        freedom = keep.sum() - 2
    else:
        slope, error = (inside, error) if factor else (0.0, 0.0)
        scatter, freedom = (y - slope * x)[keep].std(ddof=1), keep.sum() - 1
    width = (scatter**2 * (1 + 1 / keep.sum()) + (error * dx) ** 2) ** 0.5
    distance = y[out] - y[keep].mean() - slope * dx
    return distance, width, density(distance, width, freedom)


level, error = (np.array([v[k] for v in LHD.values()]) for k in (1, 2))
names, measured = ["LHD", *OTHERS], np.log([1.22, *(v[2] for v in OTHERS.values())])
print("| Axis, m | measured/ISS04, ln | " + " | ".join(f"{n}e19, {p} MW, {t} eV" for n, p, t in SETTINGS) + " |")
for title, factor in (("gyrokinetic modes", 0),) if modes else (("turbulence", 0), ("turbulence and ripple", 1)):
    table = np.array([[calculated(k, *setting, factor * e[0]) for setting in SETTINGS] for k, e in LHD.items()])
    others = [calculated(k, *v[0], factor * v[1])[1] for k, v in OTHERS.items()]
    if np.isnan(table).any() or np.isnan(others).any():
        sys.exit("run the inputs in MODES first")
    change = table[:, :, 0] - table[0, :, 0]
    print(f"\n{title}")
    for k, y, d, row in zip(LHD, level, error, change):
        print(f"| {k} | {y:.3f} +- {d:.3f} | " + " | ".join(f"{v:.3f}" for v in row) + " |")
    exponent = []
    for j, setting in enumerate(SETTINGS):
        # Exponent of the calculated factor in the measured one. A right measure gives 1
        w = 1 / error**2
        x = change[:, j] - (w * change[:, j]).sum() / w.sum()
        exponent.append(((w * x * level).sum() / (w * x * x).sum(), (w * x * x).sum() ** -0.5))
        # Chi squared of the three positions about this power, one degree of freedom
        rest = level - (w * level).sum() / w.sum() - exponent[-1][0] * x
        print(f"exponent inside LHD, {setting}: {exponent[-1][0]:.1f} +- {exponent[-1][1]:.1f}, "
              f"chi squared {(w * rest * rest).sum():.0f}")
    # The level of LHD is the mean over all positions of the axis
    x = np.array([table[:, 0, 1].mean(), *others])
    print("exponent between the devices: {:.1f} +- {:.1f}".format(*line(x, measured)))
    print("| Device | measured/ISS95, ln | calculated | distance, width without factor | with factor | gain in ln density |")
    gain = []
    for i, name in enumerate(names):
        a, b = (left_out(x, measured, *exponent[0], i, f) for f in (False, True))
        gain.append(b[2] - a[2])
        print(f"| {name} | {measured[i]:.3f} | {x[i]:.3f} | {a[0]:.2f}, {a[1]:.2f} | {b[0]:.2f}, {b[1]:.2f} | {gain[-1]:.2f} |")
    print(f"gain on left-out devices {np.mean(gain):.2f} +- {np.std(gain, ddof=1) / len(gain) ** 0.5:.2f}")
