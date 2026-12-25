#!/usr/bin/env python3
"""Axis and field strength of MILCA and GVEC in the common frame: compare.py EXPORT GVEC_DIR

EXPORT is the directory written with MILCA_NESTED_EXPORT, GVEC_DIR holds parameter.ini and the last state.
On the edge both codes take the angle of the given boundary, so |B| is compared point by point.
"""
import sys
from pathlib import Path

import gvec
import numpy as np

export, run = map(Path, sys.argv[1:])
state = gvec.load_state(run / "parameter.ini", sorted(run.glob("*State*.dat"))[-1])
axis = np.loadtxt(export / "axis.txt")
edge = np.loadtxt(export / "surface_s1.00.txt")
phi, theta = np.unique(edge[:, 0]), np.unique(edge[:, 1])
value = state.evaluate("X1", "X2", "mod_B", rho=[1.0], theta=theta, zeta=phi)
b = value.mod_B.transpose("tor", "pol", "rad").values[..., 0].ravel()
print(f"field strength on the edge: largest difference over the mean {abs(b - edge[:, 4]).max() / b.mean():.1e}")
centre = state.evaluate("X1", "X2", rho=[0.0], theta=[0.0], zeta=axis[:, 0])
moved = np.hypot(centre.X1.values.ravel() - axis[:, 1], centre.X2.values.ravel() - axis[:, 2])
print(f"axis: largest distance {moved.max():.1e} m, largest distance of the axis from the curve "
      f"{np.hypot(axis[:, 1], axis[:, 2]).max():.1e} m")
