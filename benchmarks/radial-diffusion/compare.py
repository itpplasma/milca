"""Radial diffusion of colliding orbits against drift kinetics in a stellarator (README.md).

Usage: compare.py BUILD WOUT WORK [CASE...], CASE from 0, all without
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vmec_grid import Vmec

SCALE_B, SCALE_L = 10.9, 5.3
# s, nu [1/m], electric drift omega [1/m], energy [eV], markers, step [m], angles, Legendre polynomials,
# begin and end of the measurement in collision times
CASES = [
    (0.35, 1e-1, 0, 1e3, 8000, 0.2, 25, 60, 50, 100),
    (0.35, 3e-2, 0, 1e3, 16000, 0.2, 25, 80, 8, 24),
    (0.35, 1e-2, 0, 1e3, 16000, 0.2, 31, 120, 4, 12),
    (0.35, 3e-3, 0, 1e2, 16000, 0.2, 31, 160, 4, 12),
    (0.35, 1e-3, 0, 1e2, 16000, 0.2, 31, 240, 4, 12),
    (0.35, 3e-4, 0, 1e2, 8000, 0.2, 31, 360, 4, 12),
    (0.35, 1e-3, 1e-3, 1e2, 16000, 0.2, 31, 240, 4, 12),
    (0.35, 3e-4, 1e-3, 1e2, 8000, 0.2, 31, 360, 4, 12),
    (0.35, 1e-3, 0, 1e2, 16000, 0.1, 25, 160, 4, 12),
    (0.50, 1e-2, 0, 1e3, 16000, 0.2, 31, 120, 4, 12),
]

if __name__ == "__main__":
    build, wout, work = (Path(a).resolve() for a in sys.argv[1:4])
    chosen = [int(a) for a in sys.argv[4:]] or range(len(CASES))
    work.mkdir(parents=True, exist_ok=True)
    equilibrium = Vmec(wout, SCALE_B, SCALE_L)
    if not (work / "wall.bin").exists():
        equilibrium.write_field(work / "field.bin", (96, 48, 112), label=True)
        equilibrium.write_wall(work / "wall.bin")
    print("s,step_m,nu_1_m,omega_e_1_m,classical_share,D_kinetic_1_m,D_orbits_1_m,ratio,error,"
          "rms_step_in_s,wall_time_s", flush=True)
    for k in chosen:
        s, nu, omega, energy, markers, step, angles, legendre, begin, end = CASES[k]
        x, share = equilibrium.surface_points(s)
        with open(work / f"births{k}.bin", "wb") as out:
            np.array([len(x)], "i4").tofile(out)
            x.tofile(out)
            (share / share.sum()).tofile(out)
        b, iota, g, current = equilibrium.boozer(s, angles, angles)
        with open(work / f"surface{k}.bin", "wb") as out:
            np.array([angles, angles, equilibrium.nfp], "i4").tofile(out)
            np.array([iota, g, current, equilibrium.psi_edge]).tofile(out)
            b.T.tofile(out)
        speed = np.sqrt(2 * energy * 1.602176634e-19 / 3.3435837768e-27)
        slope = omega * speed * (g + iota * current) / g * equilibrium.psi_edge
        run = subprocess.run(
            [f"{build}/benchmark_radial_diffusion"], cwd=work, check=True, text=True, stdout=subprocess.PIPE,
            input=f"&orbits births_file='births{k}.bin', surface_file='surface{k}.bin', nu={nu}, energy={energy}, "
                  f"slope={slope}, markers={markers}, step={step}, legendre={legendre}, times={begin},{end} /\n")
        print(f"{s},{step},{run.stdout.strip()}", flush=True)
