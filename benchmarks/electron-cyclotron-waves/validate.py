"""ec_heating against published measurements of absorption and deposition width.

uv run --no-project --with vmecpp python -I validate.py EC_HEATING W7X_WOUT WORK

W7X_WOUT is the wout_w7x.nc that compare.py writes. T-10, TJ-II and W7-AS are circular tori of their
major radius and field, because no equilibrium of the discharges is published.
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import vmecpp

HERE = Path(__file__).parent
RHO = np.linspace(0, 1, 101)


def torus(work, name, major, minor):
    data = {
        "lasym": False, "nfp": 1, "mpol": 6, "ntor": 0, "ntheta": 0, "nzeta": 1,
        "ns_array": [51], "ftol_array": [1e-12], "niter_array": [5000], "phiedge": -np.pi * minor**2,
        "ncurr": 0, "nstep": 200, "pmass_type": "power_series", "am": [0.0], "pres_scale": 1.0,
        "gamma": 0.0, "spres_ped": 1.0, "piota_type": "power_series", "ai": [0.9, -0.5], "delt": 0.9,
        "tcon0": 1.0, "lfreeb": False, "raxis_c": [major], "zaxis_s": [0.0],
        "rbc": [{"m": 0, "n": 0, "value": major}, {"m": 1, "n": 0, "value": minor}],
        "zbs": [{"m": 1, "n": 0, "value": minor}],
    }
    path = work / f"wout_{name}.nc"
    vmecpp.run(vmecpp.VmecInput.model_validate_json(json.dumps(data)), verbose=False).wout.save(path)
    return path


def absorbed(program, work, wout, mode, frequency, field, launcher, angles, n, t):
    text = lambda x: ", ".join(f"{v:.8e}" for v in x)
    path = work / "case.nml"
    path.write_text(f"""&heating
    equilibrium = '{wout}', mode = '{mode}', axis_field = {field}, frequency = {frequency}
    launcher = {text(launcher)}, toroidal_angle = {angles[0]}, poloidal_angle = {angles[1]}
    density = {text(n)}
    temperature = {text(t)}
/
""")
    out = subprocess.run([program, path], capture_output=True, text=True, check=True).stdout
    line = next(x for x in out.splitlines() if x.startswith("absorbed fraction"))
    return float(line.split()[2])


def summary(name, ratio):
    ratio = np.sort(ratio)
    print(f"{name}: measured/calculated median {np.median(ratio):.2f}, range {ratio[0]:.2f} to {ratio[-1]:.2f}")


def main():
    program, w7x, work = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    rows = np.loadtxt(HERE / "published/diii-d.csv", delimiter=",", usecols=(2, 3))
    summary("DIII-D width", rows[:, 1] / rows[:, 0])
    peaked = lambda t: t * (1 - RHO**2) ** 2 + 1

    # X2 across the field from the low field side, resonance on the axis, mean density of a parabola
    for name, minor, field, temperatures in ("t10", 0.3, 2.4, (1e3, 2e3)), ("tj2", 0.2, 1.0, (1e3,)):
        wout = torus(work, name, 1.5, minor)
        with open(HERE / f"published/{name}/points.csv") as f:
            points = [(float(r["x"]), float(r["y"])) for r in csv.DictReader(f)]
        for t in temperatures:
            ratio = []
            for n, eta in points:
                ours = absorbed(program, work, wout, "X", 2 * 27.99249e9 * field, field, (2.2, 0, 0), (0, 0),
                                1.5e19 * n * (1 - RHO**2), peaked(t))
                ratio.append(eta / ours)
                print(f"{name} T_e {t / 1e3:.0f} keV n {n:.2f}e19 inferred {eta:.2f} calculated {ours:.3f}")
            summary(f"{name} X2 absorption at {t / 1e3:.0f} keV", ratio)

    # W7-AS: 110 of 700 kW absorbed after more than one pass
    wout = torus(work, "w7as", 2.0, 0.17)
    for t in 300, 400, 500:
        ours = absorbed(program, work, wout, "O", 140e9, 2.5, (2.4, 0, 0), (20, 0),
                        1.8e20 * (1 - RHO**4), peaked(t))
        print(f"W7-AS O2 T_e {t} eV: measured 0.16 in all passes, calculated {ours:.3f} in the first")

    # W7-X: low power O2 beam, direct transmission
    launcher, angles = (6.50866, -6.56378, -0.38), (19.7001, 15.7)
    for t, n, text in ((350, 3e19, "transmitted 0.37"), (1500, 3.7e19, "transmitted 0.34"),
                       (7000, 4e19, "ray tracing of W7-X: absorbed at least 0.70")):
        ours = absorbed(program, work, w7x, "O", 140e9, 2.52, launcher, angles, n * (1 - RHO**6), peaked(t))
        print(f"W7-X O2 T_e {t} eV n {n:.1e}: {text}, calculated absorbed {ours:.3f}")


main()
