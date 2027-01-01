#!/usr/bin/env python3
"""Coefficients of milca_neutron_shield from the OpenMC results of shield.py.

    python shield_fit.py shield.csv first.csv > ../../src/engineering/shield_table.f90

Every error is that of a fit without one of the inner blanket thicknesses at that thickness, the largest over all of
them, or the largest residual of the whole fit. Attenuation enters down to LOWEST of the value at the wall, two orders below
any limit of a coil. Deeper points have few particles and would bend the fit where it is needed.
"""
import csv
import sys

import numpy as np
from scipy.optimize import least_squares

RW, WALL, ENERGY = 220.0, 2.5, 14.08
LOWEST = {"heat_front": 1e-6, "heat_pack": 1e-5, "fast": 1e-6}
rows = [{k: v if k in ("blanket", "shield") else float(v) for k, v in r.items()} for r in csv.DictReader(open(sys.argv[1]))]
alone = [{k: v if k == "blanket" else float(v) for k, v in r.items()} for r in csv.DictReader(open(sys.argv[2]))]
BLANKETS, SHIELDS = ("lead_lithium", "ceramic", "flibe"), ("steel_water", "carbide_water", "titanium_hydride")


def leave_out(t, fit, model, y, good=None):
    """Largest deviation at a thickness that the fit has not seen, between others that it has"""
    good = np.ones(len(t), bool) if good is None else good
    worst = np.abs(model(fit(), good) - y[good]).max()
    for v in np.unique(t)[1:-1]:
        out = (t == v) & good
        worst = max(worst, np.abs(model(fit(t != v), out) - y[out]).max())
    return worst


def saturating(t, y):
    def fit(use=np.ones(len(t), bool)):
        return least_squares(lambda p: p[0] * (1 - np.exp(-(t[use] / p[1]) ** p[2])) - y[use], [y.max(), 20, 1.1]).x
    return fit(), leave_out(t, fit, lambda p, s: p[0] * (1 - np.exp(-(t[s] / p[1]) ** p[2])), y)


def block(name, shape, rows):
    """Parameter array, one row per line"""
    print(f"    real(dp), parameter :: {name}({shape}) = reshape([ &")
    for i, r in enumerate(rows):
        print("        " + ", ".join(f"{v:.5g}_dp" for v in r) + (", &" if i < len(rows) - 1 else f"], [{shape}])"))


breeding, gains, decay = [], [], []
for blanket in BLANKETS:
    mine = [r for r in rows if r["blanket"] == blanket]
    t, y = np.array([r["blanket_cm"] for r in mine]), np.array([r["tritium"] for r in mine])
    first = [r for r in alone if r["blanket"] == blanket]
    closed, closed_error = saturating(t, y)
    single, _ = saturating(np.array([r["blanket_cm"] for r in first]), np.array([r["tritium"] for r in first]))
    breeding.append([*closed, *single, closed_error])
    gain = np.array([(r["heat_wall"] + r["heat_blanket"] + r["heat_shield"] + r["heat_pack"]) / ENERGY for r in mine])

    def fit(use=np.ones(len(t), bool)):
        return least_squares(lambda p: p[0] + p[1] * np.exp(-t[use] / p[2]) - gain[use], [1.2, 0.2, 30], bounds=(0, 200)).x
    gains.append([*fit(), leave_out(t, fit, lambda p, s: p[0] + p[1] * np.exp(-t[s] / p[2]), gain)])
    for shield in SHIELDS:
        mine = [r for r in rows if r["blanket"] == blanket and r["shield"] == shield]
        if len(mine) < 30:
            print(f"{blanket} {shield}: {len(mine)} of 30 points", file=sys.stderr)
        b, s = np.array([r["blanket_cm"] for r in mine]), np.array([r["shield_cm"] for r in mine])
        front = RW + WALL + b + s
        # The radius spreads what flows outward in the cylinder. A plane wall has no such factor
        for name, factor in (("heat_front", (front + 2.5) / RW / 5), ("heat_pack", 1), ("fast", (front + 0.5) / RW)):
            y = np.log(np.array([r[name] for r in mine]) * factor)
            use = y > np.log(LOWEST[name])
            weight = 1 / np.hypot([r[name + "_error"] / r[name] for r in mine], 0.05)
            a = np.c_[np.ones_like(b), b, s, b ** 2, s ** 2, b * s]

            def fit(keep=use):
                keep = keep & use
                return np.linalg.lstsq(a[keep] * weight[keep, None], y[keep] * weight[keep], rcond=None)[0]
            decay.append([*fit(), leave_out(b, fit, lambda p, u: a[u] @ p, y, use)])

print("""! Written by benchmarks/engineering/shield_fit.py; do not edit.
module milca_shield_table
    !! Fits to OpenMC (docs/shield.md). Blankets lead_lithium, ceramic, flibe; shields steel_water, carbide_water,
    !! titanium_hydride; thicknesses b, s in cm; every value per neutron at the wall.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    !> Largest value, length [cm], exponent of the closed blanket and of the first flight, error""")
block("breeding_fit", "7, 3", breeding)
print("    !> a + d exp(-b/length), error")
block("multiplication_fit", "4, 3", gains)
print("""    !> 1, b, s, b^2, s^2, b s in the logarithm, error. Heat of the front of the coil [MeV/cm], of the coil
    !! [MeV], fast flux over that at the wall; shields; blankets""")
block("decay_fit", "7, 3, 3, 3", decay)
print("end module milca_shield_table")
