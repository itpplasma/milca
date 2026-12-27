"""Pellets in Wendelstein 7-X, in a tokamak of the size of ITER, in one of the size of a demonstration reactor and in
the stellarator power plant Infinity Two.

Guttenfelder et al., J. Plasma Phys. 91 (2025) E83, doi 10.1017/S0022377825000339, sec. 6.1, print
for Infinity Two an end of the pellets at rho = 0.43 to 0.7 with (2 T/B)^0.843 and a shift outward by
up to 0.1 with (2 T/B)^0.35, no drift. The shape is that of Wendelstein 7-X at 2.5 times its size
instead of the unpublished one, density and temperature follow from the printed values
<n> = 1.8e20 m^-3, n(0)/<n> = 1.37 with a flat core, <T> = 7.5 keV, T(0)/<T> = 2.3, T(0.9) = 2 keV.

Baldzuhn et al., Plasma Phys. Control. Fusion 61 (2019) 095012, doi 10.1088/1361-6587/ab3567, give for
Wendelstein 7-X fuelling efficiencies of 0.77 and 0.71 from the outside (2.0e20 atoms) and 0.88 and
0.87 from the inside (0.9e20 atoms) at 170 to 230 m/s, and depths of 0.09 to 0.13 m in a discharge with
pellets from the outside. The profiles here are typical ones, not those of the discharges.
Usage: python3 -I reactors.py BUILD WORK
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TOKAMAK = "rho = 0, 0.5, 0.94, 1, density = 1.0e20, 1.0e20, 0.9e20, 0.5e20, "
PLANT = ("equilibrium = 'wout_w7x.nc', scale = 2.5, field = {field}, launch = 16.5, 0, 0, target = 14.5, 0, 0, "
         "rho = 0, 0.5, 0.6, 0.9, 1, density = 2.47e20, 2.47e20, 2.47e20, 1.0e20, 0.55e20, "
         "temperature = 17250, 12000, 9500, 2000, 200, ")
ITER = "equilibrium = 'wout_pellet_tokamak.nc', " + TOKAMAK + "temperature = 20000, 12000, 4500, 200, "
DEMO = ("equilibrium = 'wout_pellet_tokamak.nc', scale = 1.45, field = 1.11, " + TOKAMAK
        + "temperature = 25000, 15000, 5000, 200, ")
CASES = {
    "ITER size, inside": ITER + "launch = 4, 1, 0, target = 6.2, 0.4, 0, ",
    "ITER size, outside": ITER + "launch = 8.5, 0, 0, target = 6.2, 0, 0, ",
    "9 m tokamak, inside": DEMO + "launch = 5.8, 1.5, 0, target = 9, 0.6, 0, ",
    "Infinity Two, outside": PLANT,
}
PELLETS = ((2.3e-3, 300), (2.8e-3, 500), (2.8e-3, 1000))
W7X = "equilibrium = 'wout_w7x.nc', rho = 0, 0.6, 1, density = 6e19, 6e19, 1.5e19, "
W7X_OUT, W7X_IN = "launch = 6.5, 0, 0, target = 6, 0, 0, ", "launch = 5.3, 0, 0, target = 5.7, 0, 0, "
MEASURED = {
    "W7-X 2 keV, outside": (W7X + W7X_OUT + "temperature = 2000, 800, 100, ", 0.97e-3),
    "W7-X 4 keV, outside": (W7X + W7X_OUT + "temperature = 4000, 1600, 100, ", 0.97e-3),
    "W7-X 2 keV, inside": (W7X + W7X_IN + "temperature = 2000, 800, 100, ", 0.74e-3),
    "W7-X 4 keV, inside": (W7X + W7X_IN + "temperature = 4000, 1600, 100, ", 0.74e-3),
}


def run(build, work, name, text, fuel, radius, speed, x):
    (work / "case.nml").write_text(f"&pellets {text} fuel = '{fuel}', radius = {radius}, "
                                   f"speed = {speed}, field_exponent = {x}\n/\n")
    log = subprocess.run([build / "pellet_fuelling", "case.nml"], cwd=work, check=True,
                         capture_output=True, text=True).stdout.splitlines()
    v = {s[:20].strip(): [float(c) for c in s[20:].split()] for s in log if s[0] not in "# "}
    rows = [[float(c) for c in s.split()] for s in log if s[0] == " "]
    tops = [max(rows, key=lambda r: r[k]) for k in (2, 4)]
    peak = [f"{top[0] - 0.025:.2f}" if top[k] > 0 else "none" for top, k in zip(tops, (2, 4))]
    print(f"{name:22s} {1e3 * radius:5.2f} {speed:5d} {x:5.2f} {v['penetration [m]'][0]:8.3f} "
          f"{v['rho at the end'][0]:8.3f} {v['displacement [m]'][2]:8.3f}  "
          + " ".join(f"{e:.2f}" for e in v["fuelling efficiency"]) + "  " + " ".join(peak))


def main():
    build, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    work.mkdir(parents=True, exist_ok=True)
    w7x = (ROOT / "examples/nested-equilibrium/spline-fourier-w7x-standard.nml").read_text()
    w7x = w7x.replace("\n/\n", "\n  wout_file = 'wout_w7x.nc'\n/\n", 1)
    (work / "w7x.nml").write_text(w7x)
    for deck, out in ((ROOT / "examples/pellet/tokamak_equilibrium.nml", "wout_pellet_tokamak.nc"),
                      ("w7x.nml", "wout_w7x.nc")):
        if not (work / out).exists():
            subprocess.run([build / "nested_equilibrium", "--config", deck], cwd=work, check=True,
                           capture_output=True)
    print(f"{'':22s} {'r/mm':>5s} {'v':>5s} {'x':>5s} {'depth/m':>8s} {'rho_end':>8s} "
          f"{'shift/m':>8s}  efficiency 0, 1/2, 1, 2 shifts, peak rho of the source 0, 1")
    for name, (text, radius) in MEASURED.items():
        run(build, work, name, text, "H", radius, 200, 0)
    for name, case in CASES.items():
        for radius, speed in PELLETS:
            for x in (0, 0.35, 0.843):
                # 9 T on the axis, 2.52 T in the file
                run(build, work, name, case.format(field=9 / 2.52), "DT", radius, speed, x)


main()
