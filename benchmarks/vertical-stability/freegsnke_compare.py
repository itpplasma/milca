#!/usr/bin/env python3
"""Forces, margin and growth rate of vertical_stability and FreeGSNKE 4.0.0 on one synthetic tokamak.

Usage: uv run --no-project --python 3.12 --with freegsnke==4.0.0 freegsnke_compare.py PROGRAM WORK
FreeGSNKE solves the equilibrium with its coils and passive bars, vertical_stability gets the
boundary, the poloidal field on it and the same conductors.
"""
import logging
import pathlib
import subprocess
import sys

import numpy as np
from freegsnke import GSstaticsolver, build_machine, equilibrium_update, nonlinear_solve
from freegsnke.inverse import Inverse_optimizer
from freegsnke.jtor_update import ConstrainPaxisIp

program, work = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2])
work.mkdir(parents=True, exist_ok=True)
MAJOR, MINOR, CURRENT = 0.9, 0.25, 250e3
COPPER, STEEL, SIDE, BAR, BARS, POINTS = 1.7e-8, 7.2e-7, 0.06, 0.02, 48, 128
PAIRS = [(0.42, 0.2), (0.42, 0.6), (0.72, 0.85), (1.1, 0.85), (1.42, 0.65), (1.42, 0.3)]


def bars():
    angle = 2 * np.pi * (np.arange(BARS) + 0.5) / BARS
    radius = (np.cos(angle) ** 6 + np.sin(angle) ** 6) ** (-1 / 6)
    return MAJOR + 0.33 * radius * np.cos(angle), 0.62 * radius * np.sin(angle)


def machine():
    active = {}
    for k, (r, z) in enumerate(PAIRS):
        part = {"R": [r], "dR": SIDE, "dZ": SIDE, "resistivity": COPPER, "polarity": 1,
                "multiplier": 1}
        active[f"P{k}"] = {"upper": part | {"Z": [z]}, "lower": part | {"Z": [-z]}}
    passive = [{"R": float(r), "Z": float(z), "dR": BAR, "dZ": BAR, "resistivity": STEEL}
               for r, z in zip(*bars())]
    angle = np.linspace(0, 2 * np.pi, 81)
    limiter = [{"R": MAJOR + 0.02 + (MINOR + 0.02) * np.cos(t), "Z": 0.5 * np.sin(t)}
               for t in angle]
    return build_machine.tokamak(active_coils_data=active, passive_coils_data=passive,
                                 limiter_data=limiter, wall_data=limiter)


def boundary(eq):
    """Points at equal angles around the centre on the last closed surface, |B_p| there."""
    from scipy.interpolate import RectBivariateSpline
    from scipy.optimize import brentq
    psi = RectBivariateSpline(eq.R_1D, eq.Z_1D, eq.psi(), kx=5, ky=5)
    rows = []
    edge, axis = eq.psi_bndry, eq.psi_axis
    for t in 2 * np.pi * np.arange(POINTS) / POINTS:
        def label(s):
            return (psi(MAJOR + s * np.cos(t), s * np.sin(t))[0, 0] - axis) / (edge - axis) - 1
        s = brentq(label, 0.05, 0.6)
        r, z = MAJOR + s * np.cos(t), s * np.sin(t)
        slope = np.hypot(psi(r, z, dx=1)[0, 0], psi(r, z, dy=1)[0, 0])
        rows.append((r, z, slope / r))
    return np.array(rows)


def compare(elongation, alpha):
    tokamak = machine()
    eq = equilibrium_update.Equilibrium(tokamak=tokamak, Rmin=0.3, Rmax=1.55, Zmin=-1.0, Zmax=1.0,
                                        nx=65, ny=129)
    profiles = ConstrainPaxisIp(eq=eq, paxis=3e3, Ip=CURRENT, fvac=1.3, alpha_m=alpha, alpha_n=1.0)
    solver = GSstaticsolver.NKGSsolver(eq)
    angle = 2 * np.pi * np.arange(16) / 16
    isoflux = [[MAJOR + MINOR * np.cos(angle), elongation * MINOR * np.sin(angle)]]
    solver.solve(eq=eq, profiles=profiles, target_relative_tolerance=1e-8,
                 constrain=Inverse_optimizer(isoflux_set=isoflux), verbose=False,
                 l2_reg=np.array([1e-12] * len(PAIRS)))
    solver.solve(eq=eq, profiles=profiles, constrain=None, target_relative_tolerance=1e-9)
    model = nonlinear_solve.nl_solver(eq=eq, profiles=profiles, GSStaticSolver=solver,
                                      plasma_resistivity=1e-7, max_mode_frequency=1e6,
                                      mode_removal=False)
    model.calculate_Leuer_parameter()
    linear = model.linearised_sol
    rows = boundary(eq)
    np.savetxt(work / "boundary.txt", rows)
    with open(work / "coils.txt", "w") as table:
        table.write("milca-coil-table 1\n")
        for k, (r, z) in enumerate(PAIRS):
            for name, sign in (("U", 1), ("L", -1)):
                table.write(f"coil P{k}{name} rect {r} {sign * z} {SIDE} {SIDE} 1\n")
            table.write(f"circuit P{k} -1e9 1e9 P{k}U P{k}L\n")
        for k, (r, z) in enumerate(zip(*bars())):
            table.write(f"coil B{k} rect {r} {z} {BAR} {BAR} 1\ncircuit B{k} -1e9 1e9 B{k}\n")
    resistivity = ", ".join([str(COPPER)] * len(PAIRS) + [str(STEEL)] * BARS)
    (work / "case.nml").write_text(
        f"&vertical boundary_file = '{work.resolve()}/boundary.txt', points = {POINTS},\n"
        f" circuit_file = '{work.resolve()}/coils.txt', density = 1e10,\n"
        f" circuit_resistivity = {resistivity} /\n")
    text = subprocess.run([program, work / "case.nml"], capture_output=True, text=True,
                          check=True).stdout
    values = {name: [float(x) for x in line[len(name):].replace("N/m", "").split()]
              for line in text.splitlines()
              for name in ("growth rate [1/s]", "stability margin") if line.startswith(name)}
    force = float(text.split("destabilising force")[1].split()[0])
    shape = text.split("elongation")[1].split(",")[0]
    print(f"{alpha:5.1f} {shape:>10} {model.actives_destab_force:11.4e} {force:11.3e}"
          f" {model.all_coils_stab_force / model.actives_destab_force - 1:9.4f}"
          f" {values['stability margin'][0]:9.4f} {float(np.ravel(linear.stability_margin)[0].real):9.4f}"
          f" {linear.growth_rates_const_Ip[0].real:9.1f} {values['growth rate [1/s]'][0]:9.1f}"
          f" {values['growth rate [1/s]'][3]:9.1f}")


logging.disable(logging.INFO)
print("F: destabilising force per shift [N/m], m: stability margin, g: growth rate [1/s]")
print("alpha elongation F FreeGSNKE     F MILCA  m rigid   m MILCA  m deform  g deform   g MILCA"
      " g frozen flux")
for case in ((1.4, 1.0), (1.6, 1.0), (1.6, 2.0)):
    compare(*case)
