"""Charge exchange of beam ions in MILCA and ASCOT5: atoms that fly to the wall or become ions again (README.md).

Usage: exchange.py prepare BUILD WORK [MARKERS]   births and input of both codes in WORK
       exchange.py rates WORK                     rates of ASCOT5 against the formulas, before any run
       exchange.py table WORK > exchange.csv      after the runs of alpha_orbits CASE-orbits.nml and ascot5_main --in=CASE in WORK

Cases: cx-free without collisions, 1 ms, cx until the ions are thermal, both with the wall and the beam along the current.
ASCOT5 follows the gyrating particle and gives it the charge 0 or 1. Both codes take the charge exchange of Janev and Smith
(1993), (2.3.1), with atoms at rest and the stopping of Suzuki et al. (1998), constant below 10 keV per mass number.
"""
import ctypes
import re
import sys
from pathlib import Path

import numpy as np

import ascot5
from ascot5 import EDGE, KNOTS, MASS, QE, TEMPERATURE, DENSITY, work

CASES, MARKERS, TIMES = {"cx-free": False, "cx": True}, 8000, (1e-5, 1e-4, 1e-3, 1e-2, 1.0)  # name, collisions
ATOMS = [1e14, 1e14, 2e14, 1e15, 1e16, 3e17]  # ten times those of examples/fast-orbits/tokamak-orbits.nml
SHAPE = (400, 20, 40)  # nodes of the tables in energy, density and temperature


def charge_exchange(energy):
    """Cross section [m^2] at the energy [eV per mass number], A_1 to A_6 of the fit."""
    e, a = energy / 1e3, (3.2345, 235.88, 0.038371, 3.8068e-6, 1.1832e-10, 2.3713)
    return 1e-20 * a[0] * np.log(a[1] / e + a[5]) / (1 + a[2] * e + a[3] * e**3.5 + a[4] * e**5.4)


def speed(energy):
    return np.sqrt(2 * energy * QE / MASS)


def suzuki(energy, density, temperature):
    """Rate per electron [m^3/s] from the coefficients of ASCOT5, energy in eV per mass number."""
    from a5py.ascotpy.libascot import _LIBASCOT
    f, c = _LIBASCOT.suzuki_sigmav, ctypes.c_double
    f.argtypes, f.restype = [ctypes.POINTER(c), c, c, c, c, ctypes.c_int, *[ctypes.c_void_p] * 3], ctypes.c_ulong
    out, ion, one, two = c(), c(density), ctypes.c_int(1), ctypes.c_int(2)
    least = max(energy, 1e4)
    if f(out, least * QE, speed(2 * least), density, temperature * QE, 1, ctypes.byref(ion), ctypes.byref(two), ctypes.byref(one)):
        sys.exit("stopping outside of its range")
    return out.value * speed(2 * energy) / speed(2 * least)


def atoms(new):
    r, z, psi, f, axis, psi_axis, psi_edge = ascot5.geqdsk(work / "tokamak.geqdsk")
    poloidal, toroidal = ascot5.toroidal_label(r, z, psi, f, axis, psi_axis, psi_edge)
    rho = np.linspace(0, 2, 8001)
    n = np.exp(np.interp(np.interp(rho, poloidal, toroidal), KNOTS, np.log(ATOMS)))
    n[rho > EDGE**0.5] = 1.0
    new("N0_1D", rhomin=0.0, rhomax=2.0, nrho=len(rho), nspecies=1, anum=np.array([2]), znum=np.array([1]), density=n[:, None], temperature=0 * n[:, None] + 1.0)
    exchange = np.linspace(100, 9e4, 2000)
    energy, density, temperature = (np.linspace(*a, k) for a, k in zip(((50, 4.5e4), (0.9e19, 4.1e19), (90, 3100)), SHAPE))
    stopping = np.array([[[suzuki(e, n, t) for e in energy] for n in density] for t in temperature])
    # charge exchange (6) by energy and temperature of the atoms, which has no effect, and beam stopping (7) per mass number
    new("asigma_loc", nreac=2, z1=np.array([1, 1]), a1=np.array([2, 2]), z2=np.array([1, 1]), a2=np.array([2, 2]), reactype=np.array([6, 7]),
        nenergy=np.array([2000, SHAPE[0]]), energymin=np.array([100, energy[0]]), energymax=np.array([9e4, energy[-1]]),
        ndensity=np.array([1, SHAPE[1]]), densitymin=np.array([0, density[0]]), densitymax=np.array([1e30, density[-1]]),
        ntemperature=np.array([4, SHAPE[2]]), temperaturemin=np.array([0.5, temperature[0]]), temperaturemax=np.array([2, temperature[-1]]),
        sigma=np.concatenate([np.tile(charge_exchange(exchange / 2) * speed(exchange), 4), stopping.ravel()])[None])


def deck(name, collisions, markers):
    """Input of MILCA. The births do not depend on the case."""
    # the gyrating particle of ASCOT5 has the classical diffusion of its centre
    ascot5.milca(name, -19.2, True, collisions, build, markers)
    path = work / f"{name}-orbits.nml"
    text = re.sub(r"(profiles|errors|hits)_file = '[^']*',?", "", path.read_text())
    text = text.replace("&alpha", "&alpha\n  atoms = " + ", ".join(f"{a:g}" for a in ATOMS))
    if not collisions:
        text = re.sub(r"times = .*", f"times = {ascot5.FREE_TIME}\n  control%collisions = .false., control%t_max = {ascot5.FREE_TIME}, control%tolerance = 1e-8", text)
    path.write_text(text)


def rates():
    """Largest error of the rates per atom and per electron that ASCOT5 makes of its tables, against the formulas."""
    from a5py import Ascot
    from scipy.interpolate import RectBivariateSpline
    import unyt
    a5 = Ascot(str(work / "cx.h5"))
    a5.input_init(bfield=True, plasma=True, neutral=True, asigma=True)
    r, z, psi, f, axis, psi_axis, psi_edge = ascot5.geqdsk(work / "tokamak.geqdsk")
    poloidal, toroidal = ascot5.toroidal_label(r, z, psi, f, axis, psi_axis, psi_edge)
    x = np.linspace(axis[0], 2.2, 200)
    label = np.sqrt((RectBivariateSpline(r, z, psi).ev(x, 0 * x + axis[1]) - psi_axis) / (psi_edge - psi_axis))
    x, rho = x[label < EDGE**0.5 - 2e-3], np.interp(label[label < EDGE**0.5 - 2e-3], poloidal, toroidal)
    energy = np.linspace(600, 42000, 120)  # eV per mass number
    zero = np.zeros(len(x))
    for reaction, own in (("charge-exchange", np.exp(np.interp(rho, KNOTS, np.log(ATOMS)))[:, None] * charge_exchange(energy) * speed(2 * energy)),
                          ("beamstopping", np.array([[n * suzuki(e, n, t) for e in energy] for n, t in zip(np.interp(rho, KNOTS, DENSITY), np.interp(rho, KNOTS, TEMPERATURE))]))):
        found = np.array(a5.input_eval_atomiccoefs(MASS * unyt.kg, 2, 1, x * unyt.m, zero * unyt.rad, (zero + axis[1]) * unyt.m, zero * unyt.s, speed(2 * energy) * unyt.m / unyt.s, reaction))
        print(reaction, f"{found.min():.3g} to {found.max():.3g} 1/s, largest relative error {abs(found / own - 1).max():.2g}, rms {((found / own - 1)**2).mean()**0.5:.2g}")


def table():
    from a5py import Ascot
    print("case,quantity,milca,error,ascot5,error,difference,error")
    for name in CASES:
        births = ascot5.read_births(name)
        own = np.genfromtxt(work / f"{name}-ends.csv", delimiter=",", names=True)
        kind, time, energy, _ = ascot5.ends(work / f"{name}.h5", len(births))
        end = Ascot(str(work / f"{name}.h5")).data.active
        charge = np.array(end.getstate("charge", state="end"))[np.argsort(np.asarray(end.getstate("ids", state="end")))]
        born = MASS * (births[:, 3:6]**2).sum(1) / 2
        weight, mean = births[:, 6] / births[:, 6].mean(), (births[:, 6] * born).sum() / births[:, 6].sum()
        codes = [(k == 3, k == 4, k, t, e) for k, t, e in ((own["kind"], own["time_s"], own["energy_J"]), (np.where((kind == 3) & (abs(charge) < 0.5), 4, kind), time, energy))]
        rows = [(f"{who} on the wall before {t:g} s", lambda c, w=w, t=t: 1.0 * c[w] * (c[3] <= t)) for t in TIMES for w, who in ((0, "ions"), (1, "atoms"))]
        rows += [(f"energy of {who} on the wall", lambda c, w=w: c[w] * c[4] / mean) for w, who in ((0, "ions"), (1, "atoms"))]
        rows += [("energy of both on the wall", lambda c: (c[0] | c[1]) * c[4] / mean), ("not at an end", lambda c: 1.0 * (c[2] == 1))]
        for what, share in rows:
            a, b = (weight * share(c) for c in codes)
            print(name, what, *(f"{f(x):.{d}g}" for x in (a, b, a - b) for f, d in ((np.mean, 5), (lambda y: y.std(ddof=1) / len(y)**0.5, 2))), sep=",")


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        build, markers = Path(sys.argv[2]).resolve(), int(sys.argv[4]) if len(sys.argv) > 4 else MARKERS
        work.mkdir(exist_ok=True)
        ascot5.run(build / "test_fast_outside", "tokamak.geqdsk")
        (work / "wall.nml").write_text((ascot5.examples / "wall.nml").read_text())
        for name, collisions in CASES.items():
            deck(name, collisions, markers)
            ascot5.prepare(name, ascot5.read_births(name), True, True, False, collisions, atoms)
    else:
        {"rates": rates, "table": table}[sys.argv[1]]()
