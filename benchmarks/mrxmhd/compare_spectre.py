#!/usr/bin/env python3
"""Distance between the interfaces of milca_mrxmhd and of a SPECTRE state.

    compare_spectre.py INPUT.toml.mrx SPECTRE_OUT.toml [nfp]

The poloidal angles of the two codes differ, so the surfaces are compared as
curves: in planes phi = 0 .. pi/nfp, the distance from every point of the
MILCA curve to the SPECTRE curve, max and mean per interface, in mm.
"""
import sys
import tomllib

import numpy as np


def spectre_surfaces(path):
    p = tomllib.load(open(path, "rb"))["physics"]
    out = []
    for i in range(1, int(p["nvol"]) + 1):
        tab = p if i == int(p["nvol"]) else p["allrzrz"][f"interface_{i}"]
        modes = []
        for key, rc in tab["rbc"].items():
            m, n = (int(v) for v in key.strip("()").split(","))
            modes.append((m, n, rc, tab["zbs"].get(key, 0.0)))
        out.append(modes)
    return out, int(p["nfp"])


def milca_surfaces(path):
    rows = np.loadtxt(path, comments="#")
    return [[(int(m), int(n), rc, zs) for j, m, n, rc, zs in rows if int(j) == i]
            for i in sorted({int(r[0]) for r in rows})]


def curve(modes, phi, nfp, nt):
    t = np.linspace(0, 2 * np.pi, nt, endpoint=False)
    r = sum(rc * np.cos(m * t - n * nfp * phi) for m, n, rc, zs in modes)
    z = sum(zs * np.sin(m * t - n * nfp * phi) for m, n, rc, zs in modes)
    return np.c_[r, z]


def distance(points, polygon):
    # To the edges, not the corners, whose spacing would set a floor of 0.5 mm.
    edge = np.roll(polygon, -1, axis=0) - polygon
    to = points[:, None, :] - polygon[None, :, :]
    s = np.clip((to * edge).sum(2) / (edge**2).sum(1), 0, 1)
    return np.linalg.norm(to - s[:, :, None] * edge, axis=2).min(axis=1)


def main():
    mil = milca_surfaces(sys.argv[1])
    spx, nfp = spectre_surfaces(sys.argv[2])
    for i, (a, b) in enumerate(zip(mil, spx), start=1):
        dmax, dmean = 0.0, []
        for phi in np.linspace(0, np.pi / nfp, 5):
            ca, cb = curve(a, phi, nfp, 256), curve(b, phi, nfp, 16384)
            d = distance(ca, cb)
            dmax, dmean = max(dmax, d.max()), dmean + [d.mean()]
        print(f"surface {i}: max {1e3 * dmax:.2e} mm, mean {1e3 * np.mean(dmean):.2e} mm")


if __name__ == "__main__":
    main()
