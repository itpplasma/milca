"""Ion heat flux of the Cyclone case from runs of gk_tube_turb and of GX, and the free-energy account of the former.

usage: python3 -I heat_flux.py T0 FILE... > heat_flux.csv      FILE: NAME.q.dat of gk_tube_turb or NAME.out.nc of GX

One row per run: mean over t >= T0 and its standard error from the integrated autocorrelation time (the window of
src/core/series_statistics.f90). The rows "mean" are means over the runs of one code and resolution (the name up to
the last underscore) with the standard error from their spread. For runs on the card NAME.balance.dat gives the time
integrals of the drive and of each dissipation over the drive, and "open", what they leave of the change of W.
"""
import pathlib
import sys

import numpy as np


def series(path):
    if path.name.endswith(".q.dat"):
        rows = path.read_text().splitlines()
        a = np.loadtxt(rows[1 + next(i for i, r in enumerate(rows) if r.startswith("# t dt_cfl")) :])
        return "MILCA", path.name[:-6], a[:, 0], a[:, 2]
    import netCDF4

    with netCDF4.Dataset(path) as f:
        q = f["Diagnostics/HeatFlux_st"][:]
        return "GX", path.name[:-7], np.asarray(f["Grids/time"][:]), np.asarray(q[:, 0], float)


def average(x):
    n, mean = len(x), x.mean()
    d, var, tau = x - mean, x.var(), 0.5
    for lag in range(1, n // 2 + 1):
        tau += (d[:-lag] @ d[lag:]) / ((n - lag) * var)
        if lag >= 6 * tau:
            break
    tau = max(tau, 0.5)
    return mean, np.sqrt(2 * tau * var / n), n / (2 * tau)


def account(path, t0):
    if not path.exists():
        return [""] * 4
    t, w, rate, drive, *loss = np.loadtxt(path)[:].T
    m = t >= t0
    total = np.trapezoid(drive[m], t[m])
    parts = [np.trapezoid(x[m], t[m]) / total for x in loss]
    return [f"{p:.4f}" for p in parts] + [f"{1 + sum(parts) - (w[m][-1] - w[m][0]) / total:.4f}"]


t0, groups = float(sys.argv[1]), {}
print("code,run,t_first,t_last,Q_i,error,independent_samples,filter,viscosity,ends,open")
for name in sys.argv[2:]:
    path = pathlib.Path(name)
    code, run, t, q = series(path)
    m = t >= t0
    mean, error, samples = average(q[m])
    groups.setdefault((code, run.rsplit("_", 1)[0]), []).append(mean)
    parts = account(path.with_name(run + ".balance.dat"), t0)
    print(f"{code},{run},{t[m][0]:.1f},{t[m][-1]:.1f},{mean:.3f},{error:.3f},{samples:.1f}," + ",".join(parts))
for (code, run), q in groups.items():
    if len(q) > 1:
        print(f"{code},{run} mean,,,{np.mean(q):.3f},{np.std(q, ddof=1) / np.sqrt(len(q)):.3f},{len(q)},,,,")
