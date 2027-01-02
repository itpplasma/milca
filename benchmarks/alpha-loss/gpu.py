"""Time and losses of MILCA, SIMPLE and FIRM3D for the same births, on a card or on the CPU (README.md).

Usage: gpu.py CODE PROGRAM DEVICE WOUT BIRTHS TMAX MARKERS SETTING OUT. CODE is milca, simple or firm3d, PROGRAM alpha_orbits, simple.x or
"-", DEVICE cpu, gpu or gpu-double, WOUT the equilibrium at the size of a reactor, BIRTHS births_*.npz of simple-benchmark. MARKERS
is a multiple of the 2048 births, which are repeated. SETTING is TOLERANCE or TOLERANCE,K for MILCA and FIRM3D (K: with B_r, which FIRM3D
needs on a card), the integrator for SIMPLE. OUT gets one line of JSON per run with the times of loss of the first 2048.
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
        sys.exit(f"STOP {code} {setting}: {(p.stdout + p.stderr)[-800:]}")
    return p.stdout + p.stderr, wall


def milca(folder):
    tolerance, _, radial = setting.partition(",")
    np.savetxt(folder / "births.txt", B, fmt="%.17e")
    log, wall = run(folder, f"&alpha\nequilibrium='{Path(wout).resolve()}'\nbirths_file='births.txt'\nmarkers_file='ends.csv'\nenergy=3.5e6\n"
                    f"mass={MASS / 1.66053906892e-27:.12f}\ntimes={tmax}\ncontrol%t_max={tmax}\nboozer=32,32\ngrid={os.environ.get('GRID', '64,128,128')}\nsurfaces=65\nown_lambda=T\n"
                    f"most_deviation=1\ncontrol%tolerance={tolerance}\ncontrol%collisions=F\nradial={'T' if radial else 'F'}\ndevice='{device}'\n/\n", "alpha.nml")
    m = np.genfromtxt(folder / "ends.csv", delimiter=",", names=True)
    error = m["energy_J"] / ENERGY - 1
    steps = re.findall(r"attempted steps: +(\S+)", log)
    return (float(re.findall(r"orbits +([0-9.]+) s", log)[-1]), wall, np.where((m["kind"] == 3) & (m["time_s"] <= tmax), m["time_s"], np.inf),
            float(np.sqrt(np.mean(error**2))), float(steps[0]) if steps else None)


def simple(folder):
    (folder / "wout.nc").symlink_to(Path(wout).resolve())
    np.savetxt(folder / "start.dat", np.column_stack([B[:, 0], theta, phi, np.ones(len(B)), B[:, 3]]), fmt="%.16e")
    log, wall = run(folder, f"&config\ntrace_time={tmax:.6e}\nntestpart={len(B)}\nequil_input='wout.nc'\nstart='file'\nskip_passing_below=-1d10\n"
                    "particle_mass=3.97259969009d0\ncheck_losses=.false.\nremove_radial_current=.false.\nallow_poor_equilibrium=.true.\n"
                    f"poor_equilibrium_reason='comparison'\ninteg_coords='boozer'\nintegrator='{setting}'\n"
                    + "gpu_mode='production'\n" * (device != "cpu") + "/\n", "simple.in")
    c = np.loadtxt(folder / "orbit_exit_code.dat")
    c = c[np.argsort(c[:, 0])]
    steps = re.findall(r"Automatic step: (?:npoiper2|steps_per_turn) = (\d+)", log)
    return (float(re.findall(r"Particle tracing completed +([0-9.]+) s", log)[0]), wall, np.where(c[:, 1] == 1, c[:, 2], np.inf), None,
            float(steps[-1]) if steps else None)


def firm3d(folder):
    from firm3d.catapult.field import CatapultBoozerField
    from firm3d.catapult.tracing import trace_particles_boozer_gpu
    from firm3d.field.boozermagneticfield import InterpolatedBoozerField
    os.chdir(folder)
    tolerance, _, radial = setting.partition(",")
    start = time.perf_counter()
    field = InterpolatedBoozerField.from_booz_xform(wout, mpol=32, ntor=32, degree=3, ns=48, ntheta=48, nzeta=48, no_K=not radial)
    card = CatapultBoozerField(field, 48, 48, 48, precision="single" if device == "gpu" else "double")
    setup, speed = time.perf_counter() - start, np.sqrt(2 * ENERGY / MASS)
    start = time.perf_counter()
    ends, hits = trace_particles_boozer_gpu(card, B[:, :3], B[:, 3] * speed, tmax=tmax, mass=MASS, charge=CHARGE, Ekin=ENERGY, tol=float(tolerance),
                                            forget_exact_path=True)
    trace = time.perf_counter() - start

    def strength(stz):
        field.set_points(np.ascontiguousarray(stz))
        return field.modB()[:, 0]
    last = np.array([e[-1] for e in ends])
    inside = last[:, 1] < 0.99
    w = (1 - B[:, 3]**2) / strength(B[:, :3])
    error = (last[:, 4] / speed)**2 + w * strength(np.column_stack([np.minimum(last[:, 1], 0.99), last[:, 2:4]])) - 1
    return trace, setup + trace, np.array([h[0][0] if len(h) else np.inf for h in hits]), float(np.sqrt(np.mean(error[inside]**2))), None


with tempfile.TemporaryDirectory() as t:
    wout, births = str(Path(wout).resolve()), str(Path(births).resolve())
    out = Path(out).resolve()
    trace, wall, lost, energy, steps = {"milca": milca, "simple": simple, "firm3d": firm3d}[code](Path(t))
lost = np.where(np.isfinite(lost), lost, np.inf)
record = dict(code=code, device=device, equilibrium=Path(wout).stem[5:], tmax=tmax, markers=len(B), setting=setting, trace=trace, wall=round(wall, 2),
              energy=energy, steps=steps, lost=int((lost[:2048] <= tmax).sum()), host=os.uname().nodename, threads=os.environ.get("OMP_NUM_THREADS"),
              t=[float(f"{a:.6g}") if a <= tmax else None for a in lost[:2048]])
with open(out, "a") as f:
    f.write(json.dumps(record) + "\n")
print({k: v for k, v in record.items() if k != "t"}, flush=True)
