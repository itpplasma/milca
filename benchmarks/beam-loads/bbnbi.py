"""Shine-through of one beam on the wall of a tokamak in MILCA and BBNBI, the beamlet code of ASCOT5 (README.md).

Usage: bbnbi.py prepare BUILD WORK        input of both codes, BUILD holds neutral_beam and test_fast_outside
       neutral_beam CASE.nml, bbnbi5 --in=CASE --n=LINES   in WORK, for the cases plasma and empty
       bbnbi.py table WORK > bbnbi.csv
"""
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

warnings.filterwarnings("ignore")
examples = Path(__file__).resolve().parents[2] / "examples"
work = Path(sys.argv[-1]).resolve()
CASES, LINES = ("plasma", "empty"), 1000000
U = 1.66053906892e-27
EDGE = 0.99  # share of the poloidal flux at which neutral_beam ends the plasma of a G-EQDSK file
CELL = 0.04  # size [m] of the cells on the wall, which the beam meets at R = 2.2 m


def entry(text, key):
    return [float(a) for a in re.search(rf"\b{key} = ([-\d.,eE+ ]*)", text)[1].replace(",", " ").split()]


def deck():
    return (examples / "beam-loads/beam.nml").read_text()


def geqdsk(path):
    text = path.read_text()
    nr, nz = (int(a) for a in text.splitlines()[0].split()[-2:])
    v = np.array([float(a) for a in re.findall(r"[-+]?\d\.\d+E[-+]\d+", text.split("\n", 1)[1])])
    psi = v[20 + 4 * nr:20 + 4 * nr + nr * nz].reshape(nz, nr).T
    return np.linspace(v[3], v[3] + v[0], nr), np.linspace(v[4] - v[1] / 2, v[4] + v[1] / 2, nz), psi, v[20], v[5:7], v[7], v[8]


def toroidal_label(r, z, psi, axis, first, last):
    """Root of the toroidal flux over that at EDGE, as a function of the poloidal flux from 0 to EDGE, by counting points of a fine grid."""
    x, y = np.linspace(r[0], r[-1], 3001), np.linspace(z[0], z[-1], 3001)
    p = (RectBivariateSpline(r, z, psi)(x, y) - first) / (last - first)
    # leaves out the flux beyond the X-point: only the part that is connected with the axis
    from scipy.ndimage import label
    part = label(p < EDGE)[0]
    here = part == part[np.searchsorted(x, axis[0]), np.searchsorted(y, axis[1])]
    weight = np.broadcast_to(1 / x[:, None], p.shape)[here]
    flux = np.linspace(0, EDGE, 401)
    total = np.append(0, np.cumsum(np.histogram(p[here], flux, weights=weight)[0]))
    return flux, np.sqrt(total / total[-1])


def prepare(build):
    from a5py import Ascot
    from a5py.ascot5io.nbi import Injector
    work.mkdir(exist_ok=True)
    subprocess.run([build / "test_fast_outside", "tokamak.geqdsk"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    (work / "wall.nml").write_text((examples / "fast-orbits/wall.nml").read_text())
    for case in CASES:
        text = re.sub(r"\n.*births_file.*", "", deck()).replace("wall_file", "zeff = 1, wall_file").replace("shine.csv", f"{case}.csv")
        text = re.sub(r"grid_lines = \d+", f"grid_lines = {LINES}", text)
        if case == "empty":
            text = re.sub(r"density = .*", "density = 0, 0", re.sub(r"temperature = .*", "temperature = 100, 100", text))
        (work / f"{case}.nml").write_text(text)
        r, z, psi, f, axis, first, last = geqdsk(work / "tokamak.geqdsk")
        path = work / f"{case}.h5"
        path.unlink(missing_ok=True)
        new = Ascot(str(path), create=True).data.create_input
        new("B_2DS", rmin=r[0], rmax=r[-1], nr=len(r), zmin=z[0], zmax=z[-1], nz=len(z), axisr=axis[0], axisz=axis[1],
            psi=psi, psi0=first, psi1=last, br=0 * psi, bz=0 * psi, bphi=np.broadcast_to(f / r[:, None], psi.shape))
        flux, label = toroidal_label(r, z, psi, axis, first, last)
        rho = np.linspace(0, 1, 301) * EDGE**0.5
        label = np.interp(rho**2, flux, label)
        n, t = entry(text, "density"), entry(text, "temperature")
        knots = np.linspace(0, 1, len(n))
        n = np.maximum(np.append(np.interp(label, knots, n), [0, 0]), 1.0)
        t = np.append(np.interp(label, knots, t), [100.0, 100.0])
        rho = np.append(rho, [rho[-1] + 1e-4, 5.0])
        new("plasma_1D", nrho=len(rho), nion=1, anum=np.array([2]), znum=np.array([1]), mass=np.array([2.014]), charge=np.array([1]),
            rho=rho, vtor=0 * rho, edensity=n, etemperature=t, idensity=n[:, None], itemperature=t)
        wall = (work / "wall.nml").read_text()
        corners = [np.array(entry(wall, f"wall_{c}"))[:-1] for c in "rz"]
        new("wall_2D", nelements=len(corners[0]), r=corners[0], z=corners[1])
        for kind in ("E_TC", "N0_1D", "Boozer", "MHD_STAT", "asigma_loc", "opt"):
            new(kind)
        # beamlets at the centres of 40 x 80 equal parts of the grid
        angle = np.radians(entry(text, "toroidal_angle")[0])
        along, across, up = np.array([-np.cos(angle), np.sin(angle), 0]), np.array([-np.sin(angle), -np.cos(angle), 0]), np.array([0, 0, 1])
        (w, h), (fw, fh), (dw, dh) = (entry(text, k) for k in ("grid_width", "grid_focus", "divergence"))
        a, b = (q.ravel() for q in np.meshgrid(((np.arange(40) + 0.5) / 40 - 0.5) * w, ((np.arange(80) + 0.5) / 80 - 0.5) * h))
        x = np.array([entry(text, "launcher")[0], 0, 0]) + np.outer(a, across) + np.outer(b, up)
        d = along - np.outer(a / fw, across) - np.outer(b / fh, up)
        d /= np.linalg.norm(d, axis=1)[:, None]
        share = np.array(entry(text, "shares")) * [1, 2, 3]  # of the particles
        energy, power = entry(text, "energy")[0] * 1e3, entry(text, "power")[0] * 1e6
        new("nbi", ninj=1, injectors=[Injector(1, 2, 1, 2.014, energy, share / share.sum(), power, np.radians(dw), np.radians(dh), 0.0, 1e-10, 1e-10,
                                               len(a), *x.T, *d.T)])


def bbnbi(case):
    """Places and powers [W] of the markers on the wall, number of all markers."""
    import h5py
    with h5py.File(work / f"{case}.h5") as file:
        runs = file["results"]
        end = runs["bbnbi_" + runs.attrs["active"].decode()]["state"]
        r, phi, z = (end[k][:] for k in ("rprt", "phiprt", "zprt"))
        momentum = sum(end[k][:]**2 for k in ("prprt", "pphiprt", "pzprt"))
        power = end["weight"][:] * momentum / (2 * 2.014 * U)
        wall = end["walltile"][:] > 0
        unit = 1e6 * entry((work / f"{case}.nml").read_text(), "power")[0] / power.sum()
        phi = np.radians(phi)
        print(case, "power of the markers of BBNBI over that of the beam", 1 / unit, "ends", np.unique(end["endcond"][:], return_counts=True), file=sys.stderr)
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)[wall], power[wall] * unit, len(power)


def table():
    print("case,quantity,milca,error,bbnbi,error")
    for case in CASES:
        own = np.genfromtxt(work / f"{case}.csv", delimiter=",", names=True, usecols=range(5))
        codes = []
        beam = 1e6 * entry((work / f"{case}.nml").read_text(), "power")[0]
        for x, p, count in ((np.stack([own[k] for k in ("x_m", "y_m", "z_m")], 1), own["power_W"], len(own)), bbnbi(case)):
            share, mean = p / beam, (p / beam).sum()
            angle = np.arctan2(x[:, 1], x[:, 0])
            centre = (angle * p).sum() / p.sum()
            height = (x[:, 2] * p).sum() / p.sum()
            cell = np.stack([np.floor(angle * 2.2 / CELL), np.floor(x[:, 2] / CELL)], 1).astype(int)
            codes.append({"n": count, "share": (mean, np.sqrt((share**2).sum() - mean**2 / count)), "p": p, "cell": cell,
                          "angle": (np.degrees(centre), np.degrees(np.sqrt((p**2 * (angle - centre)**2).sum()) / p.sum())),
                          "height": (height, np.sqrt((p**2 * (x[:, 2] - height)**2).sum()) / p.sum()),
                          "wide": np.sqrt((p * (angle - centre)**2).sum() / p.sum()), "high": np.sqrt((p * (x[:, 2] - height)**2).sum() / p.sum()),
                          "effective": p.sum()**2 / (p**2).sum()})
        a, b = codes

        def row(what, x, dx, y, dy):
            print(case, what, f"{x:.5g}", f"{dx:.2g}", f"{y:.5g}", f"{dy:.2g}", sep=",")
        row("power on the wall over that of the beam", *a["share"], *b["share"])
        row("mean toroidal angle [deg]", *a["angle"], *b["angle"])
        row("mean height [m]", *a["height"], *b["height"])
        for k, what, unit in (("wide", "rms width [deg]", 180 / np.pi), ("high", "rms height [m]", 1)):
            row(what, a[k] * unit, a[k] * unit / np.sqrt(2 * a["effective"]), b[k] * unit, b[k] * unit / np.sqrt(2 * b["effective"]))
        low = np.minimum(a["cell"].min(0), b["cell"].min(0))
        size = np.maximum(a["cell"].max(0), b["cell"].max(0)) - low + 1
        sums = []
        for c in codes:
            i = np.ravel_multi_index((c["cell"] - low).T, size)
            sums.append([np.bincount(i, c["p"]**k, np.prod(size)) for k in (1, 2)])
        (p, pp), (q, qq) = sums
        many = (p**2 > 50 * pp) & (q**2 > 50 * qq)
        d2 = (p - q)**2 / (pp + qq)
        row("square of the difference over its variance, mean over the cells", d2[many].mean(), np.sqrt(2 / many.sum()), 1, 0)
        k = np.argmax(p + q)
        row("largest power on a cell of 4 cm [W]", p[k], np.sqrt(pp[k]), q[k], np.sqrt(qq[k]))
        row("cells", many.sum(), 0, many.sum(), 0)


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(Path(sys.argv[2]).resolve())
    else:
        table()
