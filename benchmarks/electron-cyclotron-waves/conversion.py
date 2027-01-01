"""Conversion of the O mode in a cold slab: ec_conversion against Meep, published full waves and W7-AS.

python -I conversion.py EC_CONVERSION [MEEP.csv]

MEEP.csv is the output of meep_slab.py. The published points are in published/ox-slab/points.csv.
"""
import csv
import math
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

FREQUENCY, LIGHT = 28e9, 299792458.0
OMEGA = 2 * math.pi * FREQUENCY
MASS_OVER_CHARGE = 510998.95 / LIGHT**2


def convert(program, length, field, frequency=FREQUENCY, row="converted, numerical", **entries):
    scale = length * LIGHT / (2 * math.pi * frequency)
    entries = dict(frequency=frequency, field=field, scale_length=scale, **entries)
    with tempfile.NamedTemporaryFile("w", suffix=".nml") as f:
        f.write("&conversion\n" + "\n".join(f"{k} = {v}" for k, v in entries.items()) + "\n/\n")
        f.flush()
        out = subprocess.run([program, f.name], capture_output=True, text=True, check=True).stdout
    return float(next(r for r in out.splitlines() if r.startswith(row))[30:].split()[0])


def meep(program, path):
    runs = defaultdict(dict)
    with open(path) as f:
        for r in csv.DictReader(line for line in f if "," in line):  # Meep adds its run time
            runs[tuple(float(r[k]) for k in ("k0L", "ny", "nz", "nu"))][int(r["resolution"])] = float(r["converted"])
    print("| k0 L | N_y | N_z | Meep, cells per wave length " + ", ".join(map(str, sorted(next(iter(runs.values())))))
          + " | extrapolated | its change from the coarser pair | ec_conversion | difference |")
    print("|---|---|---|---|---|---|---|---|")
    for (length, ny, nz, nu), values in runs.items():
        t = [values[k] for k in sorted(values)]
        if len(t) < 3:
            continue
        # First order, from staircases of the gyrotropic medium: halving the cell halves the error
        fine, coarse = 2 * t[-1] - t[-2], 2 * t[-2] - t[-3]
        ours = convert(program, length, 0.85 * OMEGA * MASS_OVER_CHARGE, ny=ny, nz=nz, collisions=nu * OMEGA)
        print(f"| {length:g} | {ny:g} | {nz:g} | " + ", ".join(f"{v:.4f}" for v in t)
              + f" | {fine:.4f} | {abs(fine - coarse):.4f} | {ours:.4f} | {ours - fine:+.4f} |")


def published(program):
    points = defaultdict(dict)
    with open(Path(__file__).parent / "published/ox-slab/points.csv") as f:
        for r in csv.DictReader(line for line in f if line[0] != "#"):
            points[float(r["k0L"])][r["code"]] = float(r["reflection"])
    codes = ["IPF-FDMC", "EMIT-2D", "FFW", "ERMES", "CUWA-2D", "CUWA-3D"]
    print("\n| k0 L | ec_conversion, no collisions | with 1e9 /s | " + " | ".join(codes) + " |")
    print("|---|---|---|" + "---|" * len(codes))
    squares = defaultdict(list)
    for length in sorted(points):
        waist = f"0, {4 * LIGHT / FREQUENCY}"
        ours = [1 - convert(program, length, 0.85, waist=waist, collisions=nu) for nu in (0, 1e9)]
        for code, value in points[length].items():
            squares[code].append((value - ours[code == "ERMES"]) ** 2)
        print(f"| {length:g} | {ours[0]:.3f} | {ours[1]:.3f} | "
              + " | ".join(f"{points[length][c]:.3f}" if c in points[length] else "" for c in codes) + " |")
    print("| rms difference | | | " + " | ".join(f"{math.sqrt(sum(squares[c]) / len(squares[c])):.3f}" for c in codes) + " |")


def w7as(program):
    """Laqua, review of Bernstein waves, sections 2.5 and 2.6: 70 GHz, optimum at 47 degrees from B,
    correlation length 2 cm. The bounds are the corners of the stated ranges."""
    frequency = 70e9
    omega, optimum = 2 * math.pi * frequency, math.cos(math.radians(47)) ** 2
    field = optimum / (1 - optimum) * omega * MASS_OVER_CHARGE
    print("\n| k0 L | Fluctuation | converted, smooth | rough | measured |")
    print("|---|---|---|---|---|")
    for length, level, measured in ((10, 0.25, "above 0.7"), (60, 0.02, "above 0.7"), (30, 0.20, "low or none"),
                                    (60, 0.20, "low or none")):
        smooth = convert(program, length, field, frequency=frequency)
        rough = convert(program, length, field, frequency=frequency, fluctuation=level, correlation=0.02, row="converted, rough")
        print(f"| {length} | {level} | {smooth:.3f} | {rough:.3f} | {measured} |")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        meep(sys.argv[1], sys.argv[2])
    published(sys.argv[1])
    w7as(sys.argv[1])
