#!/usr/bin/env python3
"""Relative field error of milca_mrxmhd against the Biot-Savart field of the coils.

    field_vs_biot_savart.py INPUT.toml.field island-signatures/scripts (--fraction F | --lid L)

Reads the samples (region, R, phi, Z, B_R, B_phi, B_Z) written by milca_mrxmhd
and prints per region the rms and max of |B - B_BS|/|B_BS|. The coil fields are
the W7-X (simsopt) and LHD (FOCUS) sets of island-signatures, so the vacuum
field of the coils is the exact reference.
"""
import argparse
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("field")
    ap.add_argument("scripts")
    dev = ap.add_mutually_exclusive_group(required=True)
    dev.add_argument("--fraction", type=float)
    dev.add_argument("--lid", type=float)
    a = ap.parse_args()
    sys.path.insert(0, a.scripts)
    import spectre_free_boundary as fb
    bs = fb.w7x_biot_savart(a.fraction)[0] if a.lid is None else fb.lhd_field(a.lid)[0]
    d = np.loadtxt(a.field, comments="#")
    reg, r, phi, z, b = d[:, 0].astype(int), d[:, 1], d[:, 2], d[:, 3], d[:, 4:7]
    bs.set_points(np.c_[r * np.cos(phi), r * np.sin(phi), z])
    bx = bs.B()
    ref = np.c_[np.cos(phi) * bx[:, 0] + np.sin(phi) * bx[:, 1],
                -np.sin(phi) * bx[:, 0] + np.cos(phi) * bx[:, 1], bx[:, 2]]
    sign = np.sign(np.sum(b[:, 1] * ref[:, 1]))
    err = np.linalg.norm(sign * b - ref, axis=1) / np.linalg.norm(ref, axis=1)
    for i in np.unique(reg):
        e = err[reg == i]
        print(f"region {i}: rms {np.sqrt(np.mean(e ** 2)):.3e}  max {e.max():.3e}  ({e.size} points)")


if __name__ == "__main__":
    main()
