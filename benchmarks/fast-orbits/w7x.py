"""Beam ions of W7-X from birth to a wall in MILCA and ASCOT5, field of public coils (README.md).

Usage, in this order:
  w7x.py deck WORK                    input of the equilibrium, the coils, the wall, the beam and the orbits
  nested_equilibrium --config w7x.nml, neutral_beam beam.nml   in WORK
  w7x.py field WORK                   field of the coils on a grid, only with numpy
  w7x.py prepare WORK                 input of ASCOT5
  alpha_orbits orbits.nml, ascot5_main --in=w7x   in WORK
  w7x.py table WORK > w7x.csv
"""
import re
import sys
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parents[2]
work = Path(sys.argv[2]).resolve()
PERIODS, CURRENT, DISTANCE = 5, -1.62e6, 0.10  # field periods, ampere turns of every coil in the direction of the field of the equilibrium, wall outside of the plasma [m]
DENSITY = [4.0e19, 3.9e19, 3.7e19, 3.4e19, 3.0e19, 1.0e19]
TEMPERATURE = [3000, 2800, 2200, 1400, 700, 100]
BOX, NODES = (4.2, 6.9, -1.35, 1.35), (91, 72, 91)  # R and Z [m], nodes in R, angle of one period, Z
MARKERS = 8000


def boundary():
    """Boundary of the public VMEC input, which Landreman took from a free-boundary state of the coils."""
    text = (work / "input.W7-X_standard_configuration").read_text()
    return [[(int(n), int(m), float(v)) for n, m, v in
             re.findall(name + r"\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+\d.Ee]+)", text, re.I)] for name in ("RBC", "ZBS")]


def surface(shape, theta, phi):
    r = sum(v * np.cos(m * theta - PERIODS * n * phi) for n, m, v in shape[0])
    z = sum(v * np.sin(m * theta - PERIODS * n * phi) for n, m, v in shape[1])
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], -1)


def deck():
    shape = boundary()
    text = (root / "examples/nested-equilibrium/spline-fourier-w7x-standard.nml").read_text().split("\n/\n")[0]
    text = re.sub(r"\n.*(rbc|zbs)\(.*", "", text, flags=re.I)
    for old, new in (("radial_elements = 8, degree = 3, map_mpol = 6, map_ntor = 6", "radial_elements = 12, degree = 4, map_mpol = 10, map_ntor = 10"),
                     ("mpol = 6, ntor = 6, phiedge", "mpol = 10, ntor = 10, phiedge")):
        assert old in text
        text = text.replace(old, new)
    text += "\n  wout_file = 'wout_w7x.nc',\n"
    for name, part in zip(("rbc", "zbs"), shape):
        text += "".join(f"  {name}({n},{m}) = {v:.16e},\n" for n, m, v in part)
    (work / "w7x.nml").write_text(text + "/\n")

    nt, nz, h = 120, 300, 1e-5
    theta, phi = np.meshgrid(np.arange(nt) * 2 * np.pi / nt, np.arange(nz) * 2 * np.pi / nz, indexing="ij")
    normal = np.cross(surface(shape, theta, phi + h) - surface(shape, theta, phi - h), surface(shape, theta + h, phi) - surface(shape, theta - h, phi))
    corner = surface(shape, theta, phi) + DISTANCE * normal / np.linalg.norm(normal, axis=-1)[..., None]
    with open(work / "wall.obj", "w") as f:
        for v in corner.reshape(-1, 3):
            f.write("v {:.6f} {:.6f} {:.6f}\n".format(*v))
        for i in range(nt):
            for j in range(nz):
                a, b, c, d = (p % nt * nz + q % nz + 1 for p, q in ((i, j), (i, j + 1), (i + 1, j + 1), (i + 1, j)))
                f.write(f"f {a} {b} {c}\nf {a} {c} {d}\n")
    (work / "wall.nml").write_text(f"""&geometry
  kind = 'coils', coil_file = 'W7-X.dat', coil_currents = 5*{CURRENT}, 2*0
  coil_points = 320, field_periods = {PERIODS}, stellsym = .true., b_axis_t = -1, axis_guess_m = 5.95, 0.0
  field_box_m = {BOX[0]}, {BOX[1]}, {BOX[2]}, {BOX[3]}, field_nodes = 129, 96, 129
  wall_obj = 'wall.obj', wall_obj_ds_m = 1.0, wall_obj_tag = 1, tag_names = 'wall'
/
""")
    plasma = f"  density = {', '.join(map(str, DENSITY))}\n  temperature = {', '.join(map(str, TEMPERATURE))}\n"
    # source 7 of the injector NI21, path as in benchmarks/neutral-beams/compare.py
    (work / "beam.nml").write_text(f"""&injection
  equilibrium = 'wout_w7x.nc'
  energy = 55, mass = 1.008, ion_mass = 1.008, power = 1.7, shares = 0.5, 0.3, 0.2
  launcher = 7.651017746, 14.703910247, 0.425, toroidal_angle = 2.9177514, poloidal_angle = -4.8863948, radius = 0.14
{plasma}  births_file = 'births.csv', markers = {MARKERS}
/
""")
    (work / "orbits.nml").write_text(f"""&alpha
  equilibrium = 'wout_w7x.nc', boozer = 12, 12, grid = 48, 64, 64
  beam_file = 'births.csv', mass = 1.008, charge = 1
{plasma}  ion_mass = 1.008, ion_share = 1, 0
  wall_file = 'wall.nml', hits_file = 'hits.csv', profiles_file = 'fast.csv', errors_file = 'errors.csv', markers_file = 'ends.csv'
  times = 1e-5, 1e-4, 1e-3, 1e-2, 1e-1
/
""")


def coils(points=200):
    """Corners of the 50 coils from the file of simsopt: for each coil the sine and cosine coefficients of x, y and z."""
    data, t, out = np.loadtxt(work / "W7-X.dat", delimiter=","), np.arange(points) * 2 * np.pi / points, []
    wave = np.outer(np.arange(len(data)), t)
    for k in range(5):
        q = data[:, 6 * k:6 * k + 6]
        x = np.stack([q[:, 2 * j] @ np.sin(wave) + q[:, 2 * j + 1] @ np.cos(wave) for j in range(3)], -1)
        for mirror in (1, -1):
            for w in np.arange(PERIODS) * 2 * np.pi / PERIODS:
                turn = np.array([[np.cos(w), -np.sin(w), 0], [np.sin(w), np.cos(w), 0], [0, 0, 1]])
                out.append(((x * [1, mirror, mirror]) @ turn.T, mirror * CURRENT))
    return out


def biot_savart(x):
    b = np.zeros_like(x)
    for corner, current in coils():
        r, q = x[:, None] - corner, x[:, None] - np.roll(corner, -1, 0)
        a, c = np.linalg.norm(r, axis=-1), np.linalg.norm(q, axis=-1)
        b += 1e-7 * current * np.einsum("ijk,ij->ik", np.cross(r, q), (a + c) / (a * c * (a * c + np.einsum("ijk,ijk->ij", r, q))))
    return b


def field():
    r, z = np.linspace(*BOX[:2], NODES[0]), np.linspace(*BOX[2:], NODES[2])
    half = NODES[1] // 2
    b = np.zeros((3, *NODES))
    for j in range(half + 1):
        phi = 2 * np.pi * j / PERIODS / NODES[1]
        c, s = np.cos(phi), np.sin(phi)
        rr, zz = (a.ravel() for a in np.meshgrid(r, z, indexing="ij"))
        v = np.concatenate([biot_savart(p) for p in np.array_split(np.stack([rr * c, rr * s, zz], -1), 40)])
        b[:, :, j] = np.stack([c * v[:, 0] + s * v[:, 1], c * v[:, 1] - s * v[:, 0], v[:, 2]]).reshape(3, NODES[0], NODES[2])
        # B_R(R, -phi, -Z) = -B_R, the others are even
        b[:, :, -j % NODES[1]] = b[:, :, j, ::-1] * np.array([-1, 1, 1])[:, None, None]
    np.save(work / "field.npy", b)


def label():
    """Toroidal flux over that of the edge on the grid, and the axis, from the harmonics of wout_w7x.nc. Larger than 1 outside."""
    import h5py
    from scipy.interpolate import CloughTocher2DInterpolator
    from scipy.io import netcdf_file
    path = work / "wout_w7x.nc"
    try:
        file = h5py.File(path)
    except OSError:
        file = netcdf_file(path, mmap=False).variables
    xm, xn, rmnc, zmns = (np.array(file[k][:]) for k in ("xm", "xn", "rmnc", "zmns"))
    s, theta = np.linspace(0, 1, len(rmnc)), np.arange(96) * 2 * np.pi / 96
    r, z = np.linspace(*BOX[:2], NODES[0]), np.linspace(*BOX[2:], NODES[2])
    out, axis = np.zeros(NODES), np.zeros((2, NODES[1]))
    take = np.unique(np.round(np.linspace(0, 1, 40)**2 * (len(s) - 1)).astype(int))
    for j in range(NODES[1]):
        angle = xm * theta[:, None] - xn * (2 * np.pi * j / PERIODS / NODES[1])
        x, y = rmnc[take] @ np.cos(angle).T, zmns[take] @ np.sin(angle).T
        axis[:, j] = x[0, 0], y[0, 0]
        # smooth to the outside: the shape of the edge grows from the axis
        grow = 1 + np.array([0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 12.0])[:, None]
        px = np.concatenate([[x[0, 0]], x[1:].ravel(), (x[0, 0] + grow * (x[-1] - x[0, 0])).ravel()])
        py = np.concatenate([[y[0, 0]], y[1:].ravel(), (y[0, 0] + grow * (y[-1] - y[0, 0])).ravel()])
        value = np.concatenate([[0], np.repeat(s[take][1:], 96), np.repeat(grow[:, 0]**2, 96)])
        out[:, j] = CloughTocher2DInterpolator(np.stack([px, py], -1), value)(*np.meshgrid(r, z, indexing="ij"))
    return np.maximum(out, 0), axis


def prepare():
    import ascot5
    b, (s, axis) = np.load(work / "field.npy"), label()
    small = 1e-3  # the interpolated flux must stay above its value at the axis
    path = work / "w7x.h5"
    path.unlink(missing_ok=True)
    a5 = ascot5.Ascot(str(path), create=True)
    new = a5.data.create_input
    new("B_STS", b_rmin=BOX[0], b_rmax=BOX[1], b_nr=NODES[0], b_zmin=BOX[2], b_zmax=BOX[3], b_nz=NODES[2], b_phimin=0, b_phimax=360 / PERIODS, b_nphi=NODES[1],
        psi0=-small, psi1=1, br=b[0], bphi=b[1], bz=b[2], psi=s, axis_phimin=0, axis_phimax=360 / PERIODS, axis_nphi=NODES[1], axisr=axis[0], axisz=axis[1])
    new("E_TC", exyz=np.zeros(3))
    rho = np.concatenate([np.linspace(0, 1, 201), [1 + 1e-4, 5.0]])
    radius = np.sqrt(np.maximum(rho[:201]**2 * (1 + small) - small, 0))
    n = np.concatenate([np.interp(radius, ascot5.KNOTS, DENSITY), [1.0, 1.0]])
    t = np.concatenate([np.interp(radius, ascot5.KNOTS, TEMPERATURE), [100.0, 100.0]])
    new("plasma_1D", nrho=len(rho), nion=1, anum=np.array([1]), znum=np.array([1]), mass=np.array([1.008]), charge=np.array([1]), rho=rho, vtor=0 * rho,
        edensity=n, etemperature=t, idensity=n[:, None], itemperature=t)
    lines = [line.split() for line in open(work / "wall.obj")]
    corner = np.array([v[1:] for v in lines if v[0] == "v"], float)[np.array([v[1:] for v in lines if v[0] == "f"], int) - 1]
    new("wall_3D", nelements=len(corner), x1x2x3=corner[:, :, 0], y1y2y3=corner[:, :, 1], z1z2z3=corner[:, :, 2])
    for kind in ("N0_1D", "Boozer", "MHD_STAT", "asigma_loc"):
        new(kind)
    ascot5.write_markers(new, births(), mass=1.008, mass_number=1)
    ascot5.write_options(new, wall=True, gyration=True)


def births():
    return np.genfromtxt(work / "births.csv", delimiter=",", skip_header=4)


def table():
    import ascot5
    born, ends = births(), np.genfromtxt(work / "ends.csv", delimiter=",", names=True)
    kind, time, energy, place = ascot5.ends(work / "w7x.h5", len(born))
    print("case,quantity,milca,error,ascot5,error,difference,error")
    ascot5.table("w7x", born, (ends["kind"], ends["time_s"], ends["energy_J"]), (kind, time, energy), 1.008 * ascot5.U)
    hits = np.genfromtxt(work / "hits.csv", delimiter=",", names=True)
    a = np.stack([hits[k] for k in ("x_m", "y_m", "z_m")], -1)[hits["triangle"] > 0]
    w = hits["ions_per_s"][hits["triangle"] > 0]
    total = born[:, 6].sum()
    for what, x, weight in (("milca", a, w), ("ascot5", place[kind == 3], born[kind == 3, 6])):
        # ions per born ion on twelfths of a field period and on the upper and lower half
        cell = np.floor(np.mod(np.arctan2(x[:, 1], x[:, 0]) * PERIODS / 2 / np.pi, 1) * 12).astype(int)
        for upper in (0, 1):
            for k in range(12):
                here = (cell == k) & ((x[:, 2] > 0) == upper)
                print("w7x", f"ions on {'upper' if upper else 'lower'} twelfth {k + 1} of the period in {what}", f"{weight[here].sum() / total:.4g}",
                      f"{(weight[here]**2).sum()**0.5 / total:.2g}", "", "", "", "", sep=",")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    {"deck": deck, "field": field, "prepare": prepare, "table": table}[sys.argv[1]]()
