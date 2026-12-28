"""Profiles, bootstrap current and force error of examples/edge-barrier/height.py.
Usage: check_edge_barrier.py NESTED_EQUILIBRIUM BARRIER_CURRENT NEOCLASSICAL_SURFACES"""
import pathlib
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    sys.exit(77)
SOURCE = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE / "examples/edge-barrier"))
import height  # noqa: E402

nested, barrier, neoclassical = sys.argv[1:]
failed = []


def check(name, value, expected, tolerance):
    print(f"{name}: {value:.6g}, expected {expected:.6g}")
    if not abs(value - expected) <= tolerance:
        failed.append(name)


def output(*command):
    return subprocess.run(command, check=True, capture_output=True, text=True).stdout


# ITER at 92 kPa: width 0.04 in Snyder et al. 2011. The tanh ends at the top value at x = 1 - width.
c = dict(height.INPUT)
_, _, flux, width = height.shape(c, 92e3)
check("width", width, 0.04, 0.005)
f = height.plasma(c, 92e3, np.interp(height.S, [0, 1], [0.95, 0.25]), flux, width)
top = np.interp(1 - width, f["x"], np.arange(2001))
i = int(top)
check("pressure at the top", 2 * height.E * np.interp(top, np.arange(2001), f["n"] * f["t"]), 92e3, 50)
check("pressure slope", f["dp"][i:].min(), np.gradient(f["p"], height.S)[i:].min(), 3e-3 * abs(f["dp"][i:].min()))
check("average beta", 100 * np.trapezoid(f["p"], height.S) * 2 * height.MU0 / 5.3**2 * 2 * 5.3 / 15, 1.8, 0.02)
# omega* = (dp_i/dpsi)/(e n) from differences of the profiles in the poloidal flux
psi = f["x"] * np.trapezoid(np.interp(height.S, [0, 1], [0.95, 0.25]), height.S) * flux / (2 * np.pi)
star = abs(np.gradient(f["n"] * f["t"], psi)) / f["n"]
check("diamagnetic frequency", f["star"], star.max(), 5e-3 * star.max())

# <j.B> of a parabola against the formula column of neoclassical_surfaces
output(nested, "--config", str(SOURCE / "test/edge_kink.nml"))
s = 0.5
pathlib.Path("p.prof").write_text(f"1\n {s} {8e19 * (1 - 0.6 * s)} {6e3 * (1 - 0.8 * s)} {-4.8e19} {-4.8e3}\n")
pathlib.Path("p.nml").write_text(f"""&neoclassical equilibrium = 'wout_kink.nc', s = {s}, density = 8e19, -4.8e19
 electron_temperature = 6e3, -4.8e3, ion_temperature = 6e3, -4.8e3, boozer = 12, 0 /
""")
current = float(output(barrier, "wout_kink.nc", "p.prof", "1").split()[4])
line = [x for x in output(neoclassical, "p.nml").splitlines() if not x.startswith("#")][0]
check("bootstrap current", current, float(line.split()[2]), 2e-3 * abs(current))
# the coarse mesh misses force balance by a fifth, a dropped term or flipped sign by one or more
v = np.array([x.split() for x in output(barrier, "wout_kink.nc").splitlines()], float)
check("force error", np.max(v[v[:, 0] < 0.8, 2]) / np.max(abs(v[:, 1])), 0, 0.3)
sys.exit(1 if failed else 0)
