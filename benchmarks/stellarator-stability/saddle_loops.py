"""MAKEGRID file of rectangular loops on a circular torus.

usage: python3 saddle_loops.py R0 RADIUS ROWS PER_TURN POLOIDAL_WIDTH TOROIDAL_WIDTH   (m, degrees)
"""
import sys

import numpy as np

r0, a, rows, count, dt, dp = (float(v) for v in sys.argv[1:])
SIDE = 24
u = np.arange(SIDE) / SIDE - 0.5
half = np.full(SIDE, 0.5)
theta = np.radians(dt) * np.r_[u, half, -u, -half, u[0]]
phi = np.radians(dp) * np.r_[-half, u, half, -u, -half[0]]
print("periods 1\nbegin filament\nmirror NIL")
for row in range(int(rows)):
    for k in range(int(count)):
        t, p = theta + 2 * np.pi * row / rows, phi + 2 * np.pi * k / count
        r = r0 + a * np.cos(t)
        for i, (x, y, z) in enumerate(zip(r * np.cos(p), r * np.sin(p), a * np.sin(t))):
            last = i == len(t) - 1
            print(f"{x:.10e} {y:.10e} {z:.10e} {0 if last else 1:d}", "1 loop" if last else "")
print("end")
