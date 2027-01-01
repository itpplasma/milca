#!/usr/bin/env python3
"""Forces, energies and stresses of coils against PROCESS and published values.

    PYTHONPATH=PROCESS_SOURCE python structure.py DEVICE_ENGINEERING COILS_W7X > structure.csv

The stress solver of PROCESS (MIT licence, https://github.com/ukaea/PROCESS, version in README.md)
gets the layers, stiffnesses, currents and axial force of device_engineering.
"""
import csv
import math
import re
import subprocess
import sys
import tempfile

import numpy as np
from process.models.tfcoil.base import extended_plane_strain

PROGRAM, COILS = sys.argv[1:3]
ROWS = csv.writer(sys.stdout, lineterminator="\n")
MU0 = 4e-7 * math.pi
ITER = dict(title="", field=5.3, major_radius=6.2, coils=18, radii=(2.172, 2.379, 2.993, 3.086), outer_radius=10.6,
            side_case=0.15, pack_modulus=(6e10, 1e11), inner_share=100 / 205)


def run(case, group="coil_stress"):
    with tempfile.NamedTemporaryFile("w", suffix=".in") as deck:
        text = ", ".join(f"{k}={','.join(map(repr, v)) if isinstance(v, tuple) else repr(v)}" for k, v in case.items())
        deck.write(f"&{group} {text} /\n")
        deck.flush()
        text = subprocess.run([PROGRAM, deck.name], check=True, capture_output=True, text=True).stdout
    out = {}
    for line in text.splitlines():
        if " +- " in line:
            out[line[2:46].strip()] = float(line[46:58])
        elif "toroidal" in line and "MPa" in line:
            out[line[2:6]] = [float(x) for x in re.findall(r"(?:radial|toroidal|vertical)\s+(-?[\d.]+)", line)]
    return out


def row(check, case, milca, reference, source):
    ROWS.writerow([check, case, f"{milca:.5g}", f"{reference:.5g}", f"{100 * (milca / reference - 1):.2f}", source])


def process(case):
    """Stresses at the inner side of every layer [MPa]"""
    steel, nu, n, points = 2.05e11, 0.3, 3, 101
    side, (hoop, axial) = case["side_case"], case["pack_modulus"]
    plane = np.array([steel, 1 / (side / steel + (1 - side) / hoop), steel])
    along = np.array([steel, side * steel + (1 - side) * axial, steel])
    r = np.array(case["radii"])
    current = 2 * math.pi * case["major_radius"] * case["field"] / MU0
    density = np.array([0, current / (math.pi * (r[2] ** 2 - r[1] ** 2)), 0])
    force = case["inner_share"] * math.pi * (case["field"] * case["major_radius"]) ** 2 / MU0 \
        * math.log(case["outer_radius"] / ((r[1] + r[2]) / 2))
    # In PROCESS layers inside of the given one may slip along the axis. None does for the first
    _, radial, toroidal, vertical = extended_plane_strain(np.full(n, nu), np.full(n, nu), plane, along, r, density,
                                                          force, n, points, 1)[:4]
    return [[s[i * points] / 1e6 for s in (radial, toroidal, vertical)] for i in range(n)]


ROWS.writerow(["check", "case", "milca", "reference", "deviation_percent", "source"])
thick = ITER | dict(radii=(1.2, 1.9, 2.5, 2.6), pack_modulus=(3e10, 8e10), side_case=0.3)
for name, case in (("ITER", ITER), ("thick nose", thick)):
    got, other = run(case), process(case)
    for i, layer in enumerate(("nose", "pack", "fron")):
        for k, direction in enumerate(("radial", "toroidal", "vertical")):
            if i > 0 or k > 0:
                row("layers", f"{name} {layer} {direction} stress [MPa]", got[layer][k], other[i][k], "PROCESS")

source = "ITER PDD 2.1 (2001)"
# Stiffness of the winding pack across the conductor for which it takes 60 of 142 MN/m
low, high = 3e10, 2e11
while high - low > 1e8:
    middle = (low + high) / 2
    share = run(ITER | dict(pack_modulus=(middle, 1e11)))["share of the winding pack in it"]
    low, high = (middle, high) if share < 60 / 142 else (low, middle)
got = run(ITER | dict(pack_modulus=(low, 1e11)))
print(f"stiffness of the pack across the conductor {low / 1e9:.1f} GPa", file=sys.stderr)
for label, value in (("vertical force on half a coil [MN]", 205), ("centring force of a coil [MN]", 403),
                     ("toroidal force in the vault [MN/m]", -142), ("stored energy of all coils [GJ]", 41),
                     ("largest Tresca stress of the case [MPa]", 520)):
    row("published", "ITER " + label, got[label], value, source)
for width in (0.801, 0.700):
    coil = run(dict(title="", field=5.3, major_radius=6.2, coils=18, inner_radius=2.697, outer_radius=10.6, depth=0.5925,
                    width=width), "magnet")
    row("published", f"ITER largest field [T] pack {width} m wide", coil["largest field at the conductor [T]"], 11.8, source)
coil = run(dict(title="", field=3.0, major_radius=5.5, coils_file=COILS, depth=0.192, width=0.144,
                **{f"circuit_current({i})": 17600.0 for i in range(1, 6)}))
row("published", "W7-X stored energy at 3 T [GJ]", coil["stored energy of all coils [GJ]"], 0.6, "Wanner (1999)")
# Mass at 667 MPa in one direction against 18 coils of 312 t, and against 50 coils of 5.5 t and 20 of 3 t
mass = "mass in pure tension, allowed stress [t]"
row("published", "ITER mass in pure tension [t], reference the mass of the coils", got[mass], 18 * 312, source)
row("published", "W7-X mass in pure tension [t], reference the mass of the coils", coil[mass], 50 * 5.5 + 20 * 3, "Rummel et al. (2012)")
