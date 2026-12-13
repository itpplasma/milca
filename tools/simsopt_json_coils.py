#!/usr/bin/env python3
"""Coil file and currents of one coil set in a simsopt JSON file.

Usage: simsopt_json_coils.py JSON INDEX OUTPUT

JSON is a file written by simsopt's save (class SIMSON); INDEX selects the
INDEX-th BiotSavart object (1-based). OUTPUT receives every coil of that set
in the Fourier coil format of milca_coil_fourier, one coil per six columns
with no symmetry copies left implicit; the coil currents [A] go to stdout,
comma-separated, in the same order. Read the result with expand_coils =
.false. (docs/edge-divertor.md).

Classes resolved: BiotSavart, Coil, Current, ScaledCurrent, CurveXYZFourier
and RotatedCurve. RotatedCurve(curve, phi, flip) maps the points p of curve
to R(phi) F p, with the rotation R(phi) about z and F = diag(1, -1, -1) if
flip, else the identity (simsopt src/simsopt/geo/curve.py, MIT, commit
05258a65d5673ae66475fa7eef951bca0e6d123b: gamma @ rotmat with
rotmat = R(phi)^T F). The map is linear, so it acts on the Fourier
coefficients of each order. Standard library only.
"""
import json
import math
import sys


def resolve(objs, ref):
    return objs[ref["value"]]


def array(obj):
    return obj["data"]


def current(objs, c):
    cls = c["@class"]
    if cls == "Current":
        return array(resolve(objs, c["dofs"])["x"])[0]
    if cls == "ScaledCurrent":
        return c["scale"] * current(objs, resolve(objs, c["current_to_scale"]))
    raise ValueError(f"current class {cls} not supported")


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def curve(objs, c):
    """Order, the map M with points M p, and the coefficients of p:
    coef[m] = (x_s, x_c, y_s, y_c, z_s, z_c) of order m."""
    cls = c["@class"]
    if cls == "RotatedCurve":
        order, m, coef = curve(objs, resolve(objs, c["curve"]))
        phi = c["phi"]
        rot = [[math.cos(phi), -math.sin(phi), 0.0], [math.sin(phi), math.cos(phi), 0.0],
               [0.0, 0.0, 1.0]]
        flip = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]] if c["flip"] else \
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        return order, matmul(matmul(rot, flip), m), coef
    if cls == "CurveXYZFourier":
        dofs = resolve(objs, c["dofs"])
        x = dict(zip(dofs["names"], array(dofs["x"])))
        order = c["order"]
        coef = [[x.get(f"{d}{sc}({m})", 0.0) for d in "xyz" for sc in "sc"]
                for m in range(order + 1)]
        return order, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], coef
    raise ValueError(f"curve class {cls} not supported")


def coil_set(path, index):
    with open(path) as f:
        objs = json.load(f)["simsopt_objs"]
    sets = [v for v in objs.values() if v["@class"] == "BiotSavart"]
    coils = [resolve(objs, r) for r in sets[index - 1]["coils"]]
    rows, currents = [], []
    for c in coils:
        order, m, coef = curve(objs, resolve(objs, c["curve"]))
        cols = []
        for row in coef:
            s = [row[0], row[2], row[4]]
            k = [row[1], row[3], row[5]]
            s = [sum(m[i][j] * s[j] for j in range(3)) for i in range(3)]
            k = [sum(m[i][j] * k[j] for j in range(3)) for i in range(3)]
            cols.append([s[0], k[0], s[1], k[1], s[2], k[2]])
        rows.append(cols)
        currents.append(current(objs, resolve(objs, c["current"])))
    return rows, currents


def main(argv):
    if len(argv) != 4:
        sys.exit(__doc__)
    rows, currents = coil_set(argv[1], int(argv[2]))
    order = max(len(r) for r in rows)
    with open(argv[3], "w") as f:
        for m in range(order):
            f.write(",".join(f"{v:.17e}" for r in rows
                             for v in (r[m] if m < len(r) else [0.0] * 6)) + "\n")
    print(",".join(f"{c:.17e}" for c in currents))


if __name__ == "__main__":
    main(sys.argv)
