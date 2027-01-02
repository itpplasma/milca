"""Time and losses of MILCA, SIMPLE and FIRM3D for the same births, on a card or on the CPU (README.md).

Usage: gpu.py CODE PROGRAM DEVICE WOUT BIRTHS TMAX MARKERS SETTING OUT. CODE is milca, simple or firm3d, PROGRAM alpha_orbits, simple.x or
"-", DEVICE cpu, gpu or gpu-double, WOUT the equilibrium at the size of a reactor, BIRTHS births_*.npz of simple-benchmark. MARKERS
is a multiple of the 2048 births, which are repeated. SETTING is TOLERANCE[,K][,C][,F] for MILCA and FIRM3D, or midpoint[,K] for MILCA (K: with B_r, which FIRM3D
needs on a card), INTEGRATOR[,C] for SIMPLE. C: with collisions in the plasma of slowing.py, n_e = 8.02e20 (1 - s) m^-3 of D and T in
equal parts at T = 9.825 (1 - s) keV, without a stop at thermal energy. F: MILCA collides four times as often. OUT gets one line of JSON
per run with the times of loss of the first 2048, and with C the mean energy left over that at birth of the ions still there,
its standard error, its spread and their number.
OMP_NUM_THREADS holds the number of threads, GRID the points of the field of MILCA (64,128,128).
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

code, program, device, wout, births, tmax, markers, setting, out = sys.argv[1:]
tmax, markers = float(tmax), int(markers)
MASS, CHARGE, ENERGY = 6.6446573357e-27, 2 * 1.602176634e-19, 3.5e6 * 1.602176634e-19
setting, *flags = setting.split(",")
radial, plasma, fine = (k in flags for k in "KCF")
DENSITY, TEMPERATURE, DALTON = 8.02e20, 9825.0, 1.66053906892e-27


def shape(s):
    return np.maximum(1 - s, 0.01)


z = np.load(births)
copies = markers // len(z["births"])
B, theta, phi = (np.concatenate([z[k]] * copies) for k in ("births", "th", "ph"))


def run(folder, deck, name):
    """Starts the program and returns its output and the wall time."""
    (folder / name).write_text(deck)
    start = time.perf_counter()
    p = subprocess.run([str(Path(program).resolve()), name], cwd=folder, capture_output=True, text=True)
    wall = time.perf_counter() - start
    if p.returncode:
        sys.exit(f"STOP {code} {setting}: {(p.stdout + p.stderr)[:400]} ... {(p.stdout + p.stderr)[-400:]}")
    return p.stdout + p.stderr, wall


def kept(there, energy):
    """Energy left over that at birth of the ions still there: mean, its standard error, spread, number."""
    e = energy[there]
    return [float(x) for x in (e.mean(), e.std() / np.sqrt(len(e)), e.std(), len(e))] if plasma else None


def milca(folder):
    r = np.linspace(0, 1, 101)
    collide = "control%collisions=F\n"
    if plasma:
        rows = dict(density=DENSITY * shape(r**2), temperature=TEMPERATURE * shape(r**2), births=np.ones_like(r))
        collide = "control%thermal_factor=0\n" + "control%collision_steps=8\ncontrol%collision_share=5e-4\n" * fine + "".join(
            f"{k}={','.join(f'{v:.8e}' for v in row)}\n" for k, row in rows.items())
    np.savetxt(folder / "births.txt", B, fmt="%.17e")
    steps = "control%integrator='midpoint'\n" if setting == "midpoint" else f"control%tolerance={setting}\n"
    log, wall = run(folder, f"&alpha\nequilibrium='{Path(wout).resolve()}'\nbirths_file='births.txt'\nmarkers_file='ends.csv'\nenergy=3.5e6\n"
                    f"mass={MASS / 1.66053906892e-27:.12f}\ntimes={tmax}\ncontrol%t_max={tmax}\nboozer=32,32\ngrid={os.environ.get('GRID', '64,128,128')}\nsurfaces=65\nown_lambda=T\n"
                    f"most_deviation=1\n{steps}{collide}radial={'T' if radial else 'F'}\ndevice='{device}'\nlanes={os.environ.get('LANES', '0')}\n/\n", "alpha.nml")
    m = np.genfromtxt(folder / "ends.csv", delimiter=",", names=True)
    error = m["energy_J"] / ENERGY - 1
    steps = re.findall(r"attempted steps: +(\S+)", log)
    return (float(re.findall(r"orbits +([0-9.]+) s", log)[-1]), wall, np.where((m["kind"] == 3) & (m["time_s"] <= tmax), m["time_s"], np.inf),
            None if plasma else float(np.sqrt(np.mean(error**2))), float(steps[0]) if steps else None, kept(m["kind"] == 1, m["energy_J"] / ENERGY))


def final(folder):
    from netCDF4 import Dataset
    return np.asarray(Dataset(folder / "results.nc")["zend"][:, 3]) ** 2


def simple(folder):
    (folder / "wout.nc").symlink_to(Path(wout).resolve())
    np.savetxt(folder / "start.dat", np.column_stack([B[:, 0], theta, phi, np.ones(len(B)), B[:, 3]]), fmt="%.16e")
    collide = tail = ""
    if plasma:
        s = np.linspace(0, 1, 101)
        (folder / "plasma.dat").write_text(f"{len(s)}\n" + "".join(
            f"{x:.8e} {t:.8e} {t:.8e} {t:.8e} {n:.8e} {n:.8e}\n" for x, t, n in zip(s, TEMPERATURE * shape(s), DENSITY / 2 * shape(s))))
        collide, tail = "swcoll=.true.\noutput_results_netcdf=.true.\n", "&profiles\nprofile_file='plasma.dat'\n/\n"
    log, wall = run(folder, f"&config\ntrace_time={tmax:.6e}\nntestpart={len(B)}\nequil_input='wout.nc'\nstart='file'\nskip_passing_below=-1d10\n"
                    f"particle_mass=3.97259969009d0\n{collide}check_losses=.false.\nremove_radial_current=.false.\nallow_poor_equilibrium=.true.\n"
                    f"poor_equilibrium_reason='comparison'\ninteg_coords='boozer'\nintegrator='{setting}'\n"
                    + "gpu_mode='production'\n" * (device != "cpu") + "/\n" + tail, "simple.in")
    c = np.loadtxt(folder / "orbit_exit_code.dat")
    c = c[np.argsort(c[:, 0])]
    steps = re.findall(r"Automatic step: (?:npoiper2|steps_per_turn) = (\d+)", log)
    return (float(re.findall(r"Particle tracing completed +([0-9.]+) s", log)[0]), wall, np.where(c[:, 1] == 1, c[:, 2], np.inf),
            # the explicit steps of SIMPLE end with the energy put right, so that its error is not in the output
            None if plasma or setting != "midpoint" else float(np.sqrt(np.mean((final(folder) - 1) ** 2))), float(steps[-1]) if steps else None, kept(c[:, 1] != 1, final(folder)))


def firm3d(folder):
    from firm3d.catapult.field import CatapultBoozerField
    from firm3d.catapult.tracing import trace_particles_boozer_gpu
    from firm3d.catapult.tracing import trace_particles_boozer_with_collisions_gpu
    from firm3d.field.boozermagneticfield import InterpolatedBoozerField
    from firm3d.field.collisions import ThermalBackground
    os.chdir(folder)
    start = time.perf_counter()
    field = InterpolatedBoozerField.from_booz_xform(wout, mpol=32, ntor=32, degree=3, ns=48, ntheta=48, nzeta=48, no_K=not radial)
    card = CatapultBoozerField(field, 48, 48, 48, precision="single" if device == "gpu" else "double")
    setup, speed = time.perf_counter() - start, np.sqrt(2 * ENERGY / MASS)
    start = time.perf_counter()
    if plasma:
        grounds = [ThermalBackground(lambda s, n=n: float(n * shape(s)), lambda s: float(TEMPERATURE * shape(s)), m, q) for n, m, q in (
            (DENSITY, 9.1093837015e-31, -CHARGE / 2), (DENSITY / 2, 2.0141 * DALTON, CHARGE / 2), (DENSITY / 2, 3.0160 * DALTON, CHARGE / 2))]
        e = trace_particles_boozer_with_collisions_gpu(card, B[:, :3], B[:, 3] * speed, grounds, tmax=tmax, mass=MASS, charge=CHARGE,
                                                       Ekin=ENERGY, tol=float(setting))
        trace = time.perf_counter() - start
        there = e[:, 0] >= tmax * (1 - 1e-9)
        return trace, setup + trace, np.where(there, np.inf, e[:, 0]), None, None, kept(there, (e[:, 5] / speed) ** 2)
    ends, hits = trace_particles_boozer_gpu(card, B[:, :3], B[:, 3] * speed, tmax=tmax, mass=MASS, charge=CHARGE, Ekin=ENERGY, tol=float(setting),
                                            forget_exact_path=True)
    trace = time.perf_counter() - start

    def strength(stz):
        field.set_points(np.ascontiguousarray(stz))
        return field.modB()[:, 0]
    last = np.array([e[-1] for e in ends])
    inside = last[:, 1] < 0.99
    w = (1 - B[:, 3]**2) / strength(B[:, :3])
    error = (last[:, 4] / speed)**2 + w * strength(np.column_stack([np.minimum(last[:, 1], 0.99), last[:, 2:4]])) - 1
    return trace, setup + trace, np.array([h[0][0] if len(h) else np.inf for h in hits]), float(np.sqrt(np.mean(error[inside]**2))), None, None


with tempfile.TemporaryDirectory() as t:
    wout, births = str(Path(wout).resolve()), str(Path(births).resolve())
    out = Path(out).resolve()
    trace, wall, lost, energy, steps, left = {"milca": milca, "simple": simple, "firm3d": firm3d}[code](Path(t))
lost = np.where(np.isfinite(lost), lost, np.inf)
record = dict(code=code, device=device, equilibrium=Path(wout).stem[5:], tmax=tmax, markers=len(B), setting=sys.argv[8], trace=trace, wall=round(wall, 2),
              energy=energy, steps=steps, lost=int((lost[:2048] <= tmax).sum()), all_lost=int((lost <= tmax).sum()), left=left, host=os.uname().nodename, threads=os.environ.get("OMP_NUM_THREADS"),
              t=[float(f"{a:.6g}") if a <= tmax else None for a in lost[:2048]])
with open(out, "a") as f:
    f.write(json.dumps(record) + "\n")
print({k: v for k, v in record.items() if k != "t"}, flush=True)
