"""Beam ions with collisions and losses in MILCA and ASCOT5, the same births, field and plasma (README.md).

Usage: ascot5.py prepare BUILD WORK [SHARE]   writes the births and the input of both codes into WORK, SHARE of the markers
       ascot5.py table WORK > ascot5.csv      after the runs of run.sh in WORK
       ascot5.py profiles WORK > ascot5-profiles.csv
       ascot5.py free WORK > ascot5-free.csv
"""
import re
import subprocess
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import unyt
from scipy.interpolate import RectBivariateSpline

warnings.filterwarnings("ignore")
from a5py import Ascot  # noqa: E402
from a5py.ascot5io.options import Opt  # noqa: E402

work = Path(sys.argv[3 if sys.argv[1] == "prepare" and len(sys.argv) > 3 else 2]).resolve()
examples = Path(__file__).resolve().parents[2] / "examples/fast-orbits"
U, QE = 1.66053906892e-27, 1.602176634e-19
MASS = 2.014 * U
KNOTS = np.linspace(0, 1, 6)
DENSITY = [4.0e19, 3.9e19, 3.7e19, 3.4e19, 3.0e19, 1.0e19]
TEMPERATURE = [3000, 2800, 2200, 1400, 700, 100]
EDGE = 0.99  # alpha_orbits ends the plasma of a G-EQDSK file at this share of the poloidal flux
TIMES = (1e-5, 1e-4, 1e-3, 1e-2, 1.0)
# Name, toroidal angle of the beam, wall instead of the last closed surface, gyration followed in ASCOT5, classical
# diffusion of the guiding centre in both, markers
CASES = (("along", -19.2, False, False, False, 40000), ("against", 19.2, False, False, False, 40000),
         ("along-diffusion", -19.2, False, False, True, 40000), ("against-diffusion", 19.2, False, False, True, 40000),
         ("against-wall-gyration", 19.2, True, True, True, 8000))
# Without collisions: name, case of the births and every which of them, wall and gyration
FREE, FREE_TIME = (("along-free", "along", 100, False), ("against-free", "against", 100, False),
                   ("wall-gyration-free", "against-wall-gyration", 1, True)), 1e-3


def run(*command):
    return subprocess.run([str(c) for c in command], cwd=work, check=True, text=True, capture_output=True).stdout


def geqdsk(path):
    text = path.read_text()
    nr, nz = (int(a) for a in text.splitlines()[0].split()[-2:])
    v = np.array([float(a) for a in re.findall(r"[-+]?\d\.\d+E[-+]\d+", text.split("\n", 1)[1])])
    width, height, _, left, middle, r_axis, z_axis, psi_axis, psi_edge = v[:9]
    f = v[20]
    psi = v[20 + 4 * nr:20 + 4 * nr + nr * nz].reshape(nz, nr).T
    return np.linspace(left, left + width, nr), np.linspace(middle - height / 2, middle + height / 2, nz), psi, \
        f, (r_axis, z_axis), psi_axis, psi_edge


def toroidal_label(r, z, psi, f, axis, psi_axis, psi_edge):
    """Root of the toroidal flux inside of a surface over that at EDGE, on a grid of the root of the poloidal flux."""
    spline, angle = RectBivariateSpline(r, z, psi), np.linspace(0, 2 * np.pi, 721)[:-1]
    label = np.linspace(0, 1, 201) * EDGE**0.5
    flux = np.zeros(201)
    for i, p in enumerate(label[1:], 1):
        low, high = np.zeros(720), np.full(720, 1.2)
        for _ in range(60):
            a = (low + high) / 2
            inside = (spline.ev(axis[0] + a * np.cos(angle), axis[1] + a * np.sin(angle)) - psi_axis) / (psi_edge - psi_axis) < p**2
            low, high = np.where(inside, a, low), np.where(inside, high, a)
        # integral of F/R over the area, along every ray
        x, w = np.polynomial.legendre.leggauss(16)
        d = low[:, None] * (x + 1) / 2
        flux[i] = (f * d / (axis[0] + d * np.cos(angle)[:, None]) @ w * low / 2).mean()
    return label, np.sqrt(flux / flux[-1])


def milca(name, toroidal_angle, wall, diffusion, build, markers):
    deck = (examples / "wall-beam.nml").read_text()
    deck = re.sub(r"toroidal_angle = \S+", f"toroidal_angle = {toroidal_angle},", deck).replace("markers = 1000", f"markers = {markers}")
    (work / f"{name}-beam.nml").write_text(deck.replace("wall-births.csv", f"{name}-births.csv"))
    run(build / "neutral_beam", f"{name}-beam.nml")
    deck = (examples / "wall-orbits.nml").read_text().replace("wall-births.csv", f"{name}-births.csv")
    deck = re.sub(r"profiles_file = \S+", f"markers_file = '{name}-ends.csv', profiles_file = '{name}-fast.csv', errors_file = '{name}-errors.csv'", deck)
    if not wall:
        deck = re.sub(r"wall_file = \S+ hits_file = \S+", "", deck)
    if diffusion:
        deck = deck.replace("&alpha", "&alpha\n  classical_diffusion = .true.,")
    (work / f"{name}-orbits.nml").write_text(deck)


def milca_free(name, source, every, wall):
    source = (work / f"{source}-births.csv").read_text().splitlines(True)
    (work / f"{name}-births.csv").write_text("".join(source[:4] + source[4::every]))
    (work / f"{name}-orbits.nml").write_text(f"""&alpha
  equilibrium = 'tokamak.geqdsk', boozer = 24, 0, grid = 48, 64, 14
  beam_file = '{name}-births.csv', mass = 2.014, charge = 1
  density = 2*1e10, temperature = 2*1, ion_mass = 2.014, ion_share = 1, 0
  control%t_max = {FREE_TIME}, control%tolerance = 1e-8, times = {FREE_TIME}, markers_file = '{name}-ends.csv'{", wall_file = 'wall.nml'" * wall}
/
""")


def read_births(name):
    return np.genfromtxt(work / f"{name}-births.csv", delimiter=",", skip_header=4)


def prepare(name, births, wall, gyration, diffusion, collisions=True, atoms=None):
    """atoms(new) writes the neutral gas and the cross sections of its reactions."""
    r, z, psi, f, axis, psi_axis, psi_edge = geqdsk(work / "tokamak.geqdsk")
    path = work / f"{name}.h5"
    path.unlink(missing_ok=True)
    a5 = Ascot(str(path), create=True)
    new = a5.data.create_input
    new("B_2DS", rmin=r[0], rmax=r[-1], nr=len(r), zmin=z[0], zmax=z[-1], nz=len(z), axisr=axis[0], axisz=axis[1],
        psi=psi, psi0=psi_axis, psi1=psi_edge, br=0 * psi, bz=0 * psi, bphi=np.broadcast_to(f / r[:, None], psi.shape))
    new("E_TC", exyz=np.zeros(3))
    poloidal, toroidal = toroidal_label(r, z, psi, f, axis, psi_axis, psi_edge)
    # without a plasma outside, as in MILCA
    rho = np.concatenate([poloidal, [poloidal[-1] + 1e-4, 2.0]])
    n = np.concatenate([np.interp(toroidal, KNOTS, DENSITY), [1.0, 1.0]])
    t = np.concatenate([np.interp(toroidal, KNOTS, TEMPERATURE), [100.0, 100.0]])
    new("plasma_1D", nrho=len(rho), nion=1, anum=np.array([2]), znum=np.array([1]), mass=np.array([2.014]), charge=np.array([1]),
        rho=rho, vtor=0 * rho, edensity=n, etemperature=t, idensity=n[:, None], itemperature=t)
    text = (work / "wall.nml").read_text()
    corners = [np.array([float(a) for a in re.search(rf"wall_{c} = (.*)", text)[1].strip(" ,").split(",")])[:-1] for c in "rz"]
    new("wall_2D", nelements=len(corners[0]), r=corners[0], z=corners[1])
    for kind in ("Boozer", "MHD_STAT", *(() if atoms else ("N0_1D", "asigma_loc"))):
        new(kind)
    if atoms:
        atoms(new)
    write_markers(new, births, 2.014, 2)
    write_options(new, wall, gyration, diffusion, collisions, atoms=atoms is not None)


def write_markers(new, births, mass, mass_number):
    x, v, m = births[:, :3], births[:, 3:6], len(births)
    phi = np.arctan2(x[:, 1], x[:, 0])
    c, s, one = np.cos(phi), np.sin(phi), np.ones(m)
    new("prt", n=m, ids=np.arange(1, m + 1), mass=mass * one, charge=one, r=np.hypot(x[:, 0], x[:, 1]), phi=np.degrees(phi), z=x[:, 2],
        vr=c * v[:, 0] + s * v[:, 1], vphi=c * v[:, 1] - s * v[:, 0], vz=v[:, 2], anum=mass_number * one, znum=one, weight=births[:, 6], time=0 * one)


def write_options(new, wall, gyration, diffusion=True, collisions=True, atoms=False):
    o = Opt.get_default()
    o.update(SIM_MODE=1 if gyration else 2, ENABLE_ADAPTIVE=int(not collisions), ADAPTIVE_TOL_ORBIT=1e-10, ADAPTIVE_TOL_CCOL=0.01, ADAPTIVE_MAX_DRHO=0.1, ADAPTIVE_MAX_DPHI=20,
             FIXEDSTEP_USE_USERDEFINED=int(not gyration), FIXEDSTEP_USERDEFINED=1e-7, FIXEDSTEP_GYRODEFINED=40, ENDCOND_SIMTIMELIM=1, ENDCOND_LIM_SIMTIME=10.0, ENDCOND_MAX_MILEAGE=1.0,
             ENDCOND_ENERGYLIM=1, ENDCOND_MIN_ENERGY=1.0, ENDCOND_MIN_THERMAL=1.5, ENDCOND_WALLHIT=int(wall), ENDCOND_RHOLIM=int(not wall),
             ENDCOND_MAX_RHO=EDGE**0.5, ENDCOND_MIN_RHO=0.0, ENABLE_ORBIT_FOLLOWING=1, ENABLE_COULOMB_COLLISIONS=int(collisions), DISABLE_GCDIFF_CCOLL=int(not diffusion),
             ENABLE_ATOMIC=2 * atoms)  # 2: no reactions outside of the tables, which is outside of the plasma
    if not collisions:
        o.update(ENDCOND_MAX_MILEAGE=FREE_TIME, ENDCOND_ENERGYLIM=0)
    if collisions and not wall:
        o.update(ENABLE_DIST_RHO5D=1, DIST_NBIN_RHO=100, DIST_NBIN_THETA=24, DIST_MIN_PPA=-1.1e-20, DIST_MAX_PPA=1.1e-20, DIST_NBIN_PPA=80,
                 DIST_MAX_PPE=1.1e-20, DIST_NBIN_PPE=40, DIST_MIN_CHARGE=0, DIST_MAX_CHARGE=2)
    new("opt", **o)


def ends(path, m):
    """Kind of the end as in MILCA (2 thermal, 3 lost), time, energy and place of the m markers."""
    result = Ascot(str(path)).data.active
    order = np.argsort(np.asarray(result.getstate("ids", state="end")))
    energy = np.array(result.getstate("ekin", state="end").to("J"))[order]
    time = np.array(result.getstate("mileage", state="end").to("s"))[order]
    place = np.stack([np.array(result.getstate(k, state="end").to("m"))[order] for k in "xyz"], -1)

    def ended(*conditions):
        return np.isin(np.arange(1, m + 1), np.concatenate([np.atleast_1d(result.getstate("ids", endcond=c)) for c in conditions]))
    return np.where(ended("WALL", "RHOMAX"), 3, np.where(ended("THERMAL", "EMIN"), 2, 1)), time, energy, place


def pitch_at_birth(births):
    """Of the particles in the field of the file, to compare with MILCA."""
    r, z, psi, f = geqdsk(work / "tokamak.geqdsk")[:4]
    x, v = births[:, :3], births[:, 3:6]
    phi = np.arctan2(x[:, 1], x[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    spline, major, high = RectBivariateSpline(r, z, psi), np.hypot(x[:, 0], x[:, 1]), x[:, 2]
    b = np.array([-spline.ev(major, high, dy=1) / major, f / major, spline.ev(major, high, dx=1) / major])
    speed = np.linalg.norm(v, axis=1)
    return (b[0] * (c * v[:, 0] + s * v[:, 1]) + b[1] * (c * v[:, 1] - s * v[:, 0]) + b[2] * v[:, 2]) / (speed * np.linalg.norm(b, axis=0))


def table(name, births, milca, ascot5, mass=MASS):
    """Means over the ions born with the errors over the markers. The births are equal, so the error of the difference is smaller."""
    good = np.isfinite(ascot5[2])  # ASCOT5 aborts single markers
    if not good.all():
        print(name, "markers without an end in ASCOT5", (~good).sum(), file=sys.stderr)
    births, milca, ascot5 = births[good], [x[good] for x in milca], [x[good] for x in ascot5]
    weight = births[:, 6] * len(births) / births[:, 6].sum()
    born = mass * (births[:, 3:6]**2).sum(1) / 2
    mean = (weight * born).mean()
    rows = [(f"ions lost before {t:g} s", lambda k, s, e, t=t: 1.0 * ((k == 3) & (s <= t))) for t in TIMES]
    rows += [("energy lost", lambda k, s, e: (k == 3) * e / mean), ("energy of the thermal ions", lambda k, s, e: (k == 2) * e / mean),
             ("energy given to the plasma by collisions", lambda k, s, e: (born - e) / mean),
             ("mean life of a fast ion [s]", lambda k, s, e: s), ("not at an end", lambda k, s, e: 1.0 * (k == 1))]
    for what, share in rows:
        a, b = (weight * share(*code) for code in (milca, ascot5))
        print(name, what, *(f"{f(x):.{d}g}" for x in (a, b, a - b) for f, d in ((np.mean, 5), (lambda y: y.std(ddof=1) / len(y)**0.5, 2))), sep=",")
    a, b = milca[0] == 3, ascot5[0] == 3
    for what, k in (("both codes", a & b), ("MILCA only", a & ~b), ("ASCOT5 only", b & ~a)):
        print(name, f"markers lost in {what}", k.sum(), "", "", "", "", "", sep=",")


def surfaces(rho, theta):
    """Place, field strength and weight in volume of the points at the root of the poloidal flux rho and angle theta around the axis."""
    r, z, psi, f, axis, psi_axis, psi_edge = geqdsk(work / "tokamak.geqdsk")
    spline, c, s = RectBivariateSpline(r, z, psi), np.cos(theta), np.sin(theta)
    low, high = np.zeros((len(rho), len(theta))), np.full((len(rho), len(theta)), 1.2)
    for _ in range(50):
        a = (low + high) / 2
        inside = (spline.ev(axis[0] + a * c, axis[1] + a * s) - psi_axis) / (psi_edge - psi_axis) < rho[:, None]**2
        low, high = np.where(inside, a, low), np.where(inside, high, a)
    x, y = axis[0] + low * c, axis[1] + low * s
    b = np.sqrt(f**2 + spline.ev(x, y, dx=1)**2 + spline.ev(x, y, dy=1)**2) / x
    return x, y, b, low * np.gradient(low, rho, axis=0) * x


def profiles(name):
    """Averages over the shells of MILCA. Those of ASCOT5 come from its distribution in the root of the poloidal flux, angle and
    momenta, the heat with its own friction and diffusion coefficients."""
    a5 = Ascot(str(work / f"{name}.h5"))
    with h5py.File(work / f"{name}.h5") as file:
        runs = file["results"]
        dist = runs["run_" + runs.attrs["active"].decode()]["distrho5d"]
        count = dist["ordinate"][0, :, :, 0, :, :, 0, 0]
        rho, theta, along, across = ((e[1:] + e[:-1]) / 2 for e in (dist[f"abscissa_vec_0{i}"][:] for i in (1, 2, 4, 5)))
    theta = np.radians(theta)
    x, y, b, volume = surfaces(rho, theta)
    speed = np.hypot(along[:, None], across) / MASS
    a5.input_init(bfield=True, plasma=True)
    column, zero = np.argmin(theta), np.zeros(len(rho))
    drag, spread = a5.input_eval_collcoefs(
        MASS * unyt.kg, QE * unyt.C, x[:, column] * unyt.m, zero * unyt.rad, y[:, column] * unyt.m, zero * unyt.s,
        speed.ravel() * unyt.m / unyt.s, "k", "dpara", grid=True)
    a5.input_free()
    # energy per time that a fast ion gives to electrons and to ions, also by its diffusion
    heat = -MASS * speed.ravel() * (drag.to("m/s**2").v + spread.to("m**2/s**3").v / speed.ravel())
    electrons, ions = (h.reshape(len(rho), *speed.shape) for h in (heat[0], heat[1:].sum(0)))
    number = count.sum(1)
    sums = {
        "density_m3": number.sum((1, 2)),
        "p_par_Pa": (number * along[:, None]**2).sum((1, 2)) / MASS,
        "p_perp_Pa": (number * across**2).sum((1, 2)) / MASS / 2,
        "j_fast_A_m2": QE / MASS * (count.sum(3) * along * b[:, :, None]).sum((1, 2)),
        "electrons_W_m3": (number * electrons).sum((1, 2)), "ions_W_m3": (number * ions).sum((1, 2))}
    r, z, psi, f, *rest = geqdsk(work / "tokamak.geqdsk")
    poloidal, toroidal = toroidal_label(r, z, psi, f, *rest)
    edges = np.append(rho - rho[0], 1)
    a, e = (np.genfromtxt([line for line in open(work / f"{name}-{what}.csv") if line[0] != "#"], delimiter=",", names=True)
            for what in ("fast", "errors"))
    shells = np.interp(np.append(a["rho_in"], 1), toroidal, poloidal)

    def shell(per_bin):
        return np.diff(np.interp(shells, edges, np.append(0, np.cumsum(per_bin))))

    own = 2 * np.pi * shell(volume.mean(1) * 2 * np.pi * (rho[1] - rho[0]))
    ratio = own / a["volume_m3"]
    print(name, "volume of the shells over that of MILCA, least and largest", ratio.min(), ratio.max(), file=sys.stderr)
    square = shell((volume * b**2).sum(1)) / shell(volume.sum(1))
    for what, total in sums.items():
        value = shell(total) / a["volume_m3"] / (square**0.5 if what.startswith("j") else 1)
        for k in range(len(value)):
            print(name, what, f"{a['rho_in'][k]:.3g}", f"{a['rho_out'][k]:.3g}", f"{a[what][k]:.5g}", f"{e[what][k]:.2g}", f"{value[k]:.5g}", sep=",")
        v = a["volume_m3"]
        print(name, what, 0, 1, f"{(a[what] * v).sum() / v.sum():.5g}", f"{((e[what] * v)**2).sum()**0.5 / v.sum():.2g}", f"{(value * v).sum() / v.sum():.5g}", sep=",")


def free():
    """Fate and place without collisions, medians over the ions that are lost or kept in both codes."""
    r, z, psi, f, axis, psi_axis, psi_edge = geqdsk(work / "tokamak.geqdsk")
    spline, (poloidal, toroidal) = RectBivariateSpline(r, z, psi), toroidal_label(r, z, psi, f, axis, psi_axis, psi_edge)
    print("case,births,lost in both,lost in MILCA only,lost in ASCOT5 only,median loss time [s],its difference [s],difference of rho of those kept")
    for name, *_ in FREE:
        own = np.genfromtxt(work / f"{name}-ends.csv", delimiter=",", names=True)
        kind, time, _, x = ends(work / f"{name}.h5", len(own))
        a, b = own["kind"] == 3, kind == 3
        flux = (spline.ev(np.hypot(x[:, 0], x[:, 1]), x[:, 2]) - psi_axis) / (psi_edge - psi_axis)
        apart = abs(own["s_end"]**0.5 - np.interp(np.sqrt(np.maximum(flux, 0)), poloidal, toroidal))
        print(name, len(own), (a & b).sum(), (a & ~b).sum(), (b & ~a).sum(), f"{np.median(time[b]):.3g}",
              f"{np.median(abs(own['time_s'] - time)[a & b]):.2g}", f"{np.median(apart[~a & ~b]):.2g}", sep=",")


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        build, share = Path(sys.argv[2]).resolve(), float(sys.argv[4]) if len(sys.argv) > 4 else 1
        work.mkdir(exist_ok=True)
        run(build / "test_fast_outside", "tokamak.geqdsk")
        (work / "wall.nml").write_text((examples / "wall.nml").read_text())
        for name, angle, wall, gyration, diffusion, markers in CASES:
            milca(name, angle, wall, diffusion, build, int(markers * share))
            prepare(name, read_births(name), wall, gyration, diffusion)
        for name, source, every, wall in FREE:
            milca_free(name, source, every, wall)
            prepare(name, read_births(name), wall, wall, False, collisions=False)
    elif sys.argv[1] == "free":
        free()
    elif sys.argv[1] == "profiles":
        print("case,quantity,rho_in,rho_out,milca,error,ascot5")
        for name, _, wall, *_ in CASES:
            if not wall:
                profiles(name)
    else:
        print("case,quantity,milca,error,ascot5,error,difference,error")
        for name, *_ in CASES:
            births = read_births(name)
            own = np.genfromtxt(work / f"{name}-ends.csv", delimiter=",", names=True)
            inside = own["s"] < 1
            print(name, "pitch of the particle against that of the centre in MILCA, rms",
                  np.std((pitch_at_birth(births) - own["pitch"])[inside]), file=sys.stderr)
            table(name, births, (own["kind"], own["time_s"], own["energy_J"]), ends(work / f"{name}.h5", len(births))[:3])
