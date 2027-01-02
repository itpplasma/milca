#!/usr/bin/env python3
"""Relative field error of milca_mrxmhd against the Biot-Savart field of the W7-X coils.

    field_vs_biot_savart.py INPUT.toml.field --fraction F
    field_vs_biot_savart.py --coils COILS CURRENTS --fraction F

Reads the samples (region, R, phi, Z, B_R, B_phi, B_Z) written by milca_mrxmhd
and prints per region the rms and max of |B - B_BS|/|B_BS|. The coils are the
W7-X set of simsopt (MIT). F is the ratio of planar to non-planar coil current.
The non-planar current gives a toroidally averaged B_phi of 2.5 T at R = 5.9 m,
Z = 0 for F = 0. --coils writes these coils as polygons of 720 points and their
currents, the files that milca_mrxmhd reads.
"""
import argparse

import numpy as np
from simsopt.configs.zoo import get_data
from simsopt.field import BiotSavart, Current, coils_via_symmetries

B_REF, R_REF, NFP = 2.5, 5.9, 5


def biot_savart(curves, i_nonplanar, fraction):
    currents = [Current(i_nonplanar)] * 5 + [Current(fraction * i_nonplanar)] * 2
    return BiotSavart(coils_via_symmetries(curves, currents, NFP, True))


def field_cyl(bs, r, phi, z):
    bs.set_points(np.ascontiguousarray(np.c_[r * np.cos(phi), r * np.sin(phi), z]))
    b = bs.B()
    return np.c_[np.cos(phi) * b[:, 0] + np.sin(phi) * b[:, 1],
                 -np.sin(phi) * b[:, 0] + np.cos(phi) * b[:, 1], b[:, 2]]


def w7x_field(fraction):
    curves = get_data("w7x")[0][:7]    # 5 non-planar, then 2 planar coils
    phi = np.linspace(0, 2 * np.pi / NFP, 72, endpoint=False)
    unit = field_cyl(biot_savart(curves, 1.0, 0.0), R_REF + 0 * phi, phi, 0 * phi)
    return biot_savart(curves, B_REF / abs(np.mean(unit[:, 1])), fraction)


def write_coils(field, coils, currents, points=720):
    used = [c for c in field.coils if c.current.get_value() != 0]
    with open(coils, "w") as f:
        f.write(f"{len(used)}\n")
        for k, c in enumerate(used):
            x = c.curve.gamma()
            # the curves are Fourier series, which this interpolates exactly
            x = np.fft.irfft(np.fft.rfft(x, axis=0), points, axis=0) * points / len(x)
            f.write(f"c{k} {points}\n")
            np.savetxt(f, x, fmt="%.12e")
    np.savetxt(currents, [[c.current.get_value() for c in used]], fmt="%.12e")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("field", nargs="?")
    ap.add_argument("--coils", nargs=2, metavar=("COILS", "CURRENTS"))
    ap.add_argument("--fraction", type=float, required=True)
    a = ap.parse_args()
    if a.coils:
        write_coils(w7x_field(a.fraction), *a.coils)
        return
    d = np.loadtxt(a.field, comments="#")
    reg, r, phi, z, b = d[:, 0].astype(int), d[:, 1], d[:, 2], d[:, 3], d[:, 4:7]
    ref = field_cyl(w7x_field(a.fraction), r, phi, z)
    sign = np.sign(np.sum(b[:, 1] * ref[:, 1]))
    err = np.linalg.norm(sign * b - ref, axis=1) / np.linalg.norm(ref, axis=1)
    for i in np.unique(reg):
        e = err[reg == i]
        print(f"region {i}: rms {np.sqrt(np.mean(e ** 2)):.3e}  max {e.max():.3e}  ({e.size} points)")


if __name__ == "__main__":
    main()
