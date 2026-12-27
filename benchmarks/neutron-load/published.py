"""Published wall loads of reactor designs against neutron_load.

Usage: python3 published.py BUILD, after equilibria.py in the same directory. Needs numpy.
Values: ARIES-CS from UWFDM-1322 (2007), text of section II.A, figure 3 (source, read by eye to
0.01) and figure 5, EU-DEMO and HELIAS-5 from Lion 2022, 10.1088/1741-4326/ac6a67.
"""
import csv
import pathlib
import re
import subprocess
import sys

import numpy as np

here = pathlib.Path(__file__).resolve().parent
RHO = np.linspace(0, 1, 41)
# rho and emission in figure 3 of UWFDM-1322
ARIES = ([0, .145, .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .8, 1],
         [1, .885, .79, .70, .59, .475, .365, .265, .18, .115, .065, .03, .012, .001, 0])


def table(name, values):
    return f" {name}=" + ",".join(f"{v:.5g}" for v in values) + "\n"


def run(build, name, text):
    pathlib.Path(f"{name}.nml").write_text(f"&neutrons\n{text} map_file='{name}.txt'\n/\n")
    out = subprocess.run([build / "neutron_load", f"{name}.nml"], capture_output=True, text=True)
    if out.returncode:
        sys.exit(out.stderr)
    rows = {line[:24].strip(): [float(v) for v in line[24:].split()]
            for line in out.stdout.split("damage")[0].splitlines() if "MW/m^2]" in line[:24]}
    area = float(re.search(r"wall area\s+(\S+)", out.stdout)[1])
    return area, rows, np.loadtxt(f"{name}.txt")


def aries(build):
    for distance, peak, least in ((0.05, 5.3, 0.32), (0.30, 4.4, 0.42)):
        area, rows, m = run(build, f"aries_{distance}", " equilibrium='wout_aries.nc', "
                            f"fusion_power=2.355e9, wall_distance={distance},\n"
                            + table("rho", ARIES[0]) + table("emission", ARIES[1])
                            + " source_points=8,48,32, wall_points=64,32,")
        # Cells of the publication: 7.5 degree and 0.4 m in Z. x -> mirror image covers the rest
        phi = np.degrees(np.arctan2(m[:, 1], m[:, 0])) // 7.5
        key = phi * 1000 + m[:, 2] // 0.4 + 0.5 * (np.hypot(m[:, 0], m[:, 1]) > 7.75)
        mean = [np.average(m[key == k, 4], weights=m[key == k, 3]) for k in np.unique(key)]
        print(f"ARIES-CS {distance} m: area {area:.0f} m^2, peak, least, mean "
              f"{rows['peak load [MW/m^2]'][0]:.2f} {rows['smallest load [MW/m^2]'][0]:.2f} "
              f"{rows['mean load [MW/m^2]'][0]:.2f}, in the published cells "
              f"{max(mean):.2f} {min(mean):.2f}, MCNPX {peak} {least}")


def helias(build):
    for wall in ("helias", "w7x"):
        scale = {"helias": 4.02, "w7x": 4.036}[wall]
        area, rows, _ = run(build, f"load_{wall}", f" equilibrium='wout_{wall}.nc', scale={scale},"
                            " fusion_power=3e9, wall_distance=0.3,\n" + table("rho", RHO)
                            + table("density", 3e20 * (1 - RHO**2)**0.35)
                            + table("temperature", 15 * (1 - RHO**2)**1.2)
                            + " source_points=8,48,32, wall_points=64,32,")
        print(f"HELIAS-5, shape {wall}: area {area:.0f} m^2 (2110), peak, least, mean "
              f"{rows['peak load [MW/m^2]'][0]:.2f} (1.9) "
              f"{rows['smallest load [MW/m^2]'][0]:.2f} (0.3) "
              f"{rows['mean load [MW/m^2]'][0]:.2f} (1.1)")


def demo(build):
    with open(here / "lion2022_wall.csv") as f:
        wall = np.array([[float(r["x"]), float(r["y"])] for r in csv.DictReader(f)
                         if r["curve"] == "wall"])
    with open(here / "lion2022_load.csv") as f:
        u, q = np.array([[float(r["x"]), float(r["y"])] for r in csv.DictReader(f)]).T
    _, _, m = run(build, "demo", " equilibrium='wout_demo.nc', fusion_power=2.037e9,\n"
                  + table("rho", RHO) + table("emission", (1 - RHO**2)**1.7)
                  + table("wall_r", wall[:, 0]) + table("wall_z", wall[:, 1])
                  + " wall_points=96,4, source_points=10,48,4, planes=160,")
    r, load = np.hypot(m[:, 0], m[:, 1]), m[:, 4]
    # The wall coordinate of the figure cannot be put on its wall contour, only extrema compare
    for name, part, near in (("outboard", r > 9, u < 0.5), ("inboard", r < 6, u > 0.7)):
        print(f"EU-DEMO largest load {name}: {load[part].max():.2f}, MCNP {q[near].max():.2f}, "
              f"ratio {load[part].max() / q[near].max():.2f}")
    print(f"EU-DEMO mean load: {np.average(load, weights=m[:, 3]):.2f}")


if __name__ == "__main__":
    build = pathlib.Path(sys.argv[1]).resolve()
    demo(build)
    aries(build)
    helias(build)
