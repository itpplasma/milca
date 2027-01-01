"""Temperatures of the discharges of profile_database.py with the fluxes of TGLF in place of (P13).

    uv run --no-project --with numpy python tglf_profiles.py DATA_DIR SAT_RULE [only=AUG] [rotation=0] [fast=1] [beta=0]

Density, heating, geometry and the temperatures at rho = 0.8 are measured, as for profile_transport with
mode_radii = 4: the unknowns are -dln(T_e, T_i)/drho at four radii, linear between them and down to zero on the axis,
at which the heat flux of TGLF equals the heat deposited inside. Differences to (P13): TGLF has the measured
elongation, triangularity and shift of the surfaces. fast=1: with the fast deuterium as a species, in the discharges
with its pressure in the database. beta=0: without magnetic fluctuations and pressure gradient of the line. Collisional fluxes are left out. The command tglf of GACODE has
to be in the path.
"""
import json
import pathlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "turbulent-flux"))
import channel_fluxes  # noqa: E402
import profile_database  # noqa: E402
import tglf  # noqa: E402

FACES, EDGE = 4, profile_database.EDGE
RHO = EDGE * (np.arange(FACES) + 0.5) / FACES
POINTS = [0.2, 0.4, 0.6]
STEP, LARGEST = 0.08, 0.2  # of the differences, and of a gradient per Newton step


def fluxes(plasma, rule):
    """Heat of electrons and ions over n_e T_e c_s (rho_s/a)^2."""
    surface, species = plasma
    with tempfile.TemporaryDirectory() as folder:
        tglf.write(folder, "one", surface, species, rule)
        subprocess.run(["tglf", "-e", "one", "-p", folder], capture_output=True, check=True)
        path = pathlib.Path(folder) / "one"
        order, n = json.loads((path / "case.json").read_text())["order"], len(species)
        heat = [float(x) for x in (path / "out.tglf.gbflux").read_text().split()][n : 2 * n]
    return np.array([heat[order.index(1)], sum(heat[i] for i, k in enumerate(order) if k != 1 and species[k]["fast"] == "F")])


class Model:
    def __init__(self, folder, label, rotation, fast, beta):
        self.d = channel_fluxes.Archived(folder, label, fast)
        self.beta = beta
        self.rho = np.linspace(0, 1, 51)
        self.edge = [np.interp(EDGE, self.rho, self.d(name)) for name in ("te", "ti")]
        self.measured = [self.d(name).copy() for name in ("te", "ti")]
        self.r = np.interp(RHO, self.rho, self.d.r / self.d.a)
        self.rotation = rotation

    def start(self):
        g = [-np.gradient(np.log(t), self.rho) for t in self.measured]
        return np.clip([np.interp(RHO, self.rho, x) for x in g], 0.3, 8)

    def set(self, g):
        """Temperatures from the gradients."""
        for name, edge, one in zip(("te", "ti"), self.edge, g):
            slope = np.interp(self.rho, [0, *RHO], [0, *one])
            total = np.concatenate([[0], np.cumsum((slope[1:] + slope[:-1]) / 2 * np.diff(self.rho))])
            t = edge * np.exp(np.interp(EDGE, self.rho, total) - total)
            self.d.data[name][:, :2] = t[:, None]

    def plasma(self, k, up=(1, 1)):
        return channel_fluxes.local_plasma(self.d, self.r[k], self.beta, self.rotation, *up)

    def balance(self):
        return np.array([self.d.balance(r) for r in self.r]).T


def solve(model, rule, pool, steps=50, tolerance=0.03, width=0.005):
    """Newton steps, each limited, of the gradients. Where the flux of TGLF jumps across the demand as a mode appears,
    the gradient of the jump is the solution. Returns the relative step within which the last gradients are enclosed."""
    g = model.start()
    trust, last = np.full((2, FACES), LARGEST), np.zeros((2, FACES))
    for _ in range(steps):
        model.set(g)
        jobs = [model.plasma(k, up) for up in ((1, 1), (1 + STEP, 1), (1, 1 + STEP)) for k in range(FACES)]
        q = np.array(list(pool.map(lambda x: fluxes(x, rule), jobs))).reshape(3, FACES, 2)
        need = model.balance()
        miss = (need - q[0].T) / np.maximum(np.abs(need).sum(0) / 2, 1e-9)
        # A residual that changes its sign was overshot, as at a threshold
        trust = np.clip(np.where(miss * last < 0, trust / 2, trust * 1.2), 1e-3, LARGEST)
        last = miss
        error = np.where(np.abs(miss) < tolerance, 0, trust).max()
        if error < width:
            break
        print(np.round(g, 2).tolist(), np.round(miss, 2).tolist(), file=sys.stderr)
        # Balance by differences in all gradients, since the exchange couples the radii
        unknown = np.concatenate([x for x in g])
        slope = np.zeros((2 * FACES, 2 * FACES))
        for j in range(2 * FACES):
            h = np.zeros(2 * FACES)
            h[j] = 0.05 * unknown[j]
            model.set((unknown + h).reshape(2, FACES))
            slope[:, j] = (need - model.balance()).ravel() / h[j]
        model.set(g)
        for k in range(FACES):
            for i in range(2):
                slope[i * FACES + k, k] += (q[1, k, i] - q[0, k, i]) / (STEP * g[0, k])
                slope[i * FACES + k, FACES + k] += (q[2, k, i] - q[0, k, i]) / (STEP * g[1, k])
        scale = np.tile(np.abs(need).sum(0) / 2, 2)
        move = np.linalg.solve(slope / scale[:, None] + 1e-3 * np.eye(2 * FACES), miss.ravel()).reshape(2, FACES)
        move /= g
        stable = np.abs(q[:, :, :]).max((0, 2)) < 1e-3 * np.abs(need).sum(0)
        move[:, stable] = LARGEST
        g = np.clip(g * np.exp(np.clip(move, -trust, trust)), 0.05, 30)
    return error


def main(folder, rule, only="", rotation="1", fast="0", beta="1"):
    print("discharge,rule,rotation,fast ions,beta,quantity,model over measurement at rho 0.2, 0.4, 0.6,error of the gradients")
    with ThreadPoolExecutor(12) as pool:
        for label, *_ in profile_database.DISCHARGES:
            if only not in label:
                continue
            try:
                model = Model(folder, label, int(rotation), int(fast), float(beta))
            except KeyError:
                continue
            error = solve(model, int(rule), pool)
            for name, t in zip(("te", "ti"), model.measured):
                ratio = np.interp(POINTS, model.rho, model.d(name)) / np.interp(POINTS, model.rho, t)
                print(label, f"SAT{rule}", rotation, fast, beta, name, *(f"{x:.3f}" for x in ratio), f"{error:.3f}", sep=",", flush=True)


if __name__ == "__main__":
    main(*(x for x in sys.argv[1:] if "=" not in x), **dict(x.split("=") for x in sys.argv[1:] if "=" in x))
