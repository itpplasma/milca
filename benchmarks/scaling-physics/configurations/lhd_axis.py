"""Vacuum equilibria of LHD with the magnetic axis moved by a uniform vertical field.

Usage: lhd_axis.py coils.lhd OUTDIR AXIS_M MINOR_M [BETA0_PERCENT]. Coils: FOCUS (github.com/PrincetonUniversity/FOCUS,
e4bb49b0, examples/lhd/coils.lhd), axis of the vacuum field at 3.60 m. The currents of the three pairs of poloidal
coils change such that they add a vertical field without gradient and curvature in the midplane at R = 3.75 m.
VMEC++ (proximafusion/vmecpp, MIT) finds the equilibrium with free boundary, zero toroidal current and the
toroidal flux of a plasma of the given minor radius. Writes wout_AXIS.nc.
"""
import sys
from pathlib import Path

import numpy as np
import vmecpp

coils, out, target, minor = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
beta = float(sys.argv[5]) / 100 if len(sys.argv) > 5 else 0.0
MU0, PERIODS, CENTRE = 4e-7 * np.pi, 10, 3.75
lines = coils.read_text().split("\n")
group, points = {}, []
for k, line in enumerate(lines):
    w = line.split()
    if len(w) not in (4, 6) or k < 3:
        continue
    points.append([float(x) for x in w[:4]])
    if len(w) == 6:
        g = int(w[4])
        group.setdefault(g, []).append(np.array(points))
        points = []


def vertical(g, r):
    """B_z of a group at (r, 0, 0), its currents as in the file."""
    b = 0.0
    for c in group[g]:
        a, e = c[:-1, :3] - [r, 0, 0], c[1:, :3] - [r, 0, 0]
        la, le = np.linalg.norm(a, axis=1), np.linalg.norm(e, axis=1)
        factor = (la + le) / (la * le * (la * le + (a * e).sum(1)))
        b += MU0 / (4 * np.pi) * (c[:-1, 3] * factor * np.cross(a, e)[:, 2]).sum()
    return b


h = 0.1
matrix = np.array([[vertical(g, CENTRE), (vertical(g, CENTRE + h) - vertical(g, CENTRE - h)) / (2 * h),
                    (vertical(g, CENTRE + h) - 2 * vertical(g, CENTRE) + vertical(g, CENTRE - h)) / h**2] for g in (3, 4, 5)]).T
per_tesla = np.linalg.solve(matrix, [1.0, 0.0, 0.0])
print("relative change of the currents OV, IS, IV per T", per_tesla)


grid = vmecpp.MakegridParameters(
    normalize_by_currents=False, assume_stellarator_symmetry=True, number_of_field_periods=PERIODS,
    r_grid_minimum=2.5, r_grid_maximum=5.0, number_of_r_grid_points=101,
    z_grid_minimum=-1.25, z_grid_maximum=1.25, number_of_z_grid_points=101, number_of_phi_grid_points=36)
table = vmecpp.MagneticFieldResponseTable.from_coils_file(coils, grid)


def equilibrium(dipole):
    # Factors of the currents HC1, HC2, OV, IS, IV
    currents = np.concatenate([np.ones(2), 1 + dipole * per_tesla])
    mpol, ntor = 8, 6
    values = dict(
        lasym=False, nfp=PERIODS, mpol=mpol, ntor=ntor, ntheta=0, nzeta=36, ncurr=1, curtor=0.0, gamma=0.0,
        ns_array=np.array([17, 51]), niter_array=np.array([5000, 20000]), ftol_array=np.array([1e-9, 1e-12]),
        phiedge=SIGN * np.pi * minor**2 * 2.97 * 3.67 / target, delt=0.7, nstep=500, lfreeb=True, mgrid_file="none",
        extcur=currents, nvacskip=6, pmass_type="power_series",
        am=np.array([1.0, -1.0]), pres_scale=beta * 2.9**2 / (2 * MU0), pcurr_type="power_series", ac=np.array([0.0]))
    rbc, zbs = [], []
    for m, n, r, z in first:
        if m < mpol and abs(n) <= ntor:
            shift = target - 3.60 if m == 0 and n == 0 else 0.0
            size = minor / 0.60 if m > 0 else 1.0
            rbc.append({"m": m, "n": n, "value": r * size + shift})
            zbs.append({"m": m, "n": n, "value": z * size})
    values |= dict(rbc=rbc, zbs=zbs, raxis_c=[target] + [0.0] * ntor, zaxis_s=[0.0] * (ntor + 1))
    case = vmecpp.VmecInput.model_validate(values)
    result = vmecpp.run(case, magnetic_field=table, max_threads=8, verbose=False)
    w = result.wout
    return result, float(np.asarray(w.raxis_cc)[0])


SIGN = -1
# First guess: the boundary next to the coils, rows n, m, R, -, -, Z
first = []
for line in coils.with_name("plasma.boundary").read_text().split("\n"):
    w = line.split()
    if len(w) == 6 and not line.startswith("#"):
        first.append((int(w[1]), int(w[0]), float(w[2]), float(w[5])))
trace, d = [], 0.0
for step in range(8):
    result, axis = equilibrium(d)
    w = result.wout
    print(f"dipole {d:.4f} T, axis {axis:.4f} m, minor {w.Aminor_p:.4f}, major {w.Rmajor_p:.4f}, iota {w.iotaf[0]:.3f} "
          f"{w.iotaf[-1]:.3f}", flush=True)
    trace.append((d, axis))
    if abs(axis - target) < 2e-3:
        break
    if len(trace) == 1:
        d = 0.02 * np.sign(target - axis)
    else:
        (a, x), (b, y) = trace[-2:]
        d = b + (target - y) * (b - a) / (y - x)
w.save(out / f"wout_{target:.2f}.nc")
