"""Saturated heat fluxes of nonlinear GX runs with fast ions against the quasilinear rule (I8).

usage: nonlinear.py collect DIRECTORY > results/gx_nonlinear.csv     DIRECTORY/CASE/gx.out.nc, needs netCDF4, numpy
       nonlinear.py compare                                          with results/transport.csv

Units n_e T_e c_s (rho_s/a)^2. The mean is that of the second half of a run. Its error is the scatter of the means
of five equal parts of this half over 5^(1/2), the drift the change from the first to the second part of the half in
units of the mean. A run whose flux still rises or falls by more than three errors has not settled.
"""
import csv
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).parent
BLOCKS = 5


def collect(root):
    import netCDF4
    import numpy as np

    print("case,end,mean of each species,error of each species,drift of the ions")
    for path in sorted(pathlib.Path(root).glob("*/gx.out.nc")):
        data = netCDF4.Dataset(path)
        time = np.array(data["Grids"]["time"][:])
        heat = np.array(data["Diagnostics"]["HeatFlux_st"][:])
        late = heat[time > time[-1] / 2]
        means = np.array([x.mean(0) for x in np.array_split(late, BLOCKS)])
        halves = [x.mean(0) for x in np.array_split(late, 2)]
        print(path.parent.name, f"{time[-1]:.0f}", *(f"{x:.4g}" for x in late.mean(0)),
              *(f"{x:.2g}" for x in means.std(0, ddof=1) / math.sqrt(BLOCKS)),
              f"{(halves[1][0] - halves[0][0]) / late.mean(0)[0]:.2f}", sep=",")


def read(name):
    with open(HERE / "results" / name) as f:
        return [row for row in csv.reader(f)][1:]


def compare():
    rule = {r[0].replace(" ", "_"): [float(x) for x in r[2::2] if x.strip()] for r in read("transport.csv")}
    print("case, end: GX with error, rule, for ions, electrons, fast ions; ions of the rule over GX")
    for name, end, *x in read("gx_nonlinear.csv"):
        n = len(x) // 2
        mean, error = [float(y) for y in x[:n]], [float(y) for y in x[n:2 * n]]
        ours = rule.get(name.replace("fine_", ""))
        if ours is None:
            continue
        print(f"{name:26} {end:>4}", *(f"{m:8.2f} +- {e:5.2f} {o:8.2f} |" for m, e, o in zip(mean, error, ours)),
              f"{ours[0] / mean[0]:.2f}, drift {x[-1]}", *["not settled"] * (abs(float(x[-1])) * mean[0] > 3 * error[0]))


if __name__ == "__main__":
    {"collect": collect, "compare": compare}[sys.argv[1]](*sys.argv[2:])
