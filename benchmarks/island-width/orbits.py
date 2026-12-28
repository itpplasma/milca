# /// script
# requires-python = ">=3.11"
# ///
"""Tables of docs/island-kinetics.md#independent-calculation from runs of benchmark_island_orbits

python3 orbits.py RUN.out ...

Reads RUN.out and the input RUN.nml beside it. Runs that differ only in the seed are averaged, with
the standard error of their mean. Unfinished runs are left out and named on the standard error.
"""
import math
import re
import sys
from pathlib import Path
from statistics import mean, stdev

PLACES = [0.1, 0.5, 0.9, 1.7]  # x of the profiles, at the nearest bins


def entry(text, name, default=None):
    found = re.search(rf"\b{name}\s*=\s*([-+.\deEdD]+)", text)
    return float(re.sub("[dD]", "e", found[1])) if found else default


def read(path, bins):
    """Solver R and residual, marker R, far currents and lines x, or None without the end"""
    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    solver = [list(map(float, w[1:])) for w in lines if w[0] == "solver"]
    markers = [list(map(float, w[1:])) for w in lines if w[0] == "markers"]
    profile = [list(map(float, w[1:])) for w in lines if w[0] == "x"]
    return (solver[0], markers[0], profile) if markers and len(profile) == bins else None


def measured(values, digits):
    if len(values) < 2:
        return f"{values[0]:.{digits}f} ± ?"
    return f"{mean(values):.{digits}f} ± {stdev(values)/math.sqrt(len(values)):.{digits}f}"


def main():
    cases = {}
    for path in map(Path, sys.argv[1:]):
        text = path.with_suffix(".nml").read_text()
        run = read(path, entry(text, "bins", 60))
        key = re.sub(r"\bseed\s*=\s*\d+", "", text)
        if run is None:
            print(f"{path}: not finished", file=sys.stderr)
        else:
            cases.setdefault(key, []).append(run)
    # Not in the input: defaults of the program
    parameters = [(entry(k, "half", 3e-3)/entry(k, "gyroradius", 3e-3),
                   entry(k, "diffusion", 1e-2), entry(k, "collisionality", 1e-3), k) for k in cases]
    parameters.sort(key=lambda p: (-p[2], -p[1], p[0]))
    print("| \\(\\nu_*\\) | \\(D\\tau/w^2\\) over \\(m\\lvert L\\rvert\\) "
          "| \\(w\\) over poloidal gyroradius | runs | \\(R\\), orbits | solver "
          "| ions, orbits | solver | electrons, orbits | solver | residual of the potential |")
    print("|" + "---|"*11)
    for width, diffusion, collisionality, key in parameters:
        runs = cases[key]
        row = [f"{collisionality:g}", f"{diffusion:g}", f"{width:.2f}", str(len(runs))]
        for k in range(3):
            row += [measured([r[1][k] for r in runs], 3), f"{mean(r[0][2 + k] for r in runs):.3f}"]
        print("|", " | ".join(row), "|", f"{max(r[0][1] for r in runs):.0e} |")
    for width, diffusion, collisionality, key in parameters:
        runs = cases[key]
        print(f"\n\\(\\nu_*={collisionality:g}\\), \\(D\\tau/w^2={diffusion:g}\\,m|L|\\), "
              f"\\(w={width:.2f}\\) gyroradii:\n")
        print("| \\(x\\) | density of ions, orbits | solver | of electrons, orbits | solver "
              "| current of ions, orbits | solver | of electrons, orbits | solver |")
        print("|" + "---|"*9)
        x = [line[0] for line in runs[0][2]]
        for place in PLACES:
            j = min(range(len(x)), key=lambda i: abs(x[i] - place))
            row = [f"{x[j]:.2f}"]
            # Columns of markers and solver, whose current is the deviation from the far one
            far = runs[0][0][5]
            for column, offset in ((1, 0), (9, 0), (5, far), (13, 1 - far)):
                row += [measured([r[2][j][column] for r in runs], 3),
                        f"{mean(r[2][j][column + 2] for r in runs) + offset:.3f}"]
            print("|", " | ".join(row), "|")


if __name__ == "__main__":
    main()
