#!/usr/bin/env python3
"""Growth rates of tcv.csv with vertical_stability. Usage: tcv_compare.py PROGRAM WORK [key=value ...]"""
import pathlib
import statistics
import subprocess
import sys

program, work = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2])
change = dict(item.split("=") for item in sys.argv[3:])
work.mkdir(parents=True, exist_ok=True)
rows = [tuple(map(float, line.split(","))) for line in
        (pathlib.Path(__file__).parent / "tcv.csv").read_text().splitlines()
        if not line.startswith("#")]
BASE = {
    "major_radius": 0.87, "minor_radius": 0.235, "current": 255e3, "density": 3e19,
    "poloidal_beta": 0.3, "internal_inductance": 1.0, "points": 96, "wall_points": 256,
    "wall_centre": 0.88, "wall_half_width": 0.27, "wall_half_height": 0.77, "wall_exponent": 8,
    "wall_sheet_resistance": 4.0e-5,
}
ratios = [[], []]
print("elongation triangularity height measured  shifted current  frozen flux")
for kappa, delta, height, measured in rows:
    entries = BASE | change | {"elongation": kappa, "triangularity": delta, "height": height}
    path = work / "case.nml"
    path.write_text("&vertical " + ", ".join(f"{k} = {v}" for k, v in entries.items()) + " /\n")
    text = subprocess.run([program, path], capture_output=True, text=True, check=True).stdout
    line = next(x for x in text.splitlines() if x.startswith("growth rate [1/s]"))
    rates = float(line.split()[3]), float(line.split()[6])
    for store, rate in zip(ratios, rates):
        store.append(rate / measured)
    print(f"{kappa:8.3f} {delta:9.3f} {height:9.3f} {measured:9.0f} "
          + " ".join(f"{r:9.0f} {r / measured:6.2f}" for r in rates))
for name, store in zip(("shifted current", "frozen flux"), ratios):
    print(f"{name}: median {statistics.median(store):.2f}, {min(store):.2f} to {max(store):.2f}")
