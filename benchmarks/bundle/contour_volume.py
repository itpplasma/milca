"""Volume inside of contours of the poloidal flux in a G-EQDSK file, by bisection on rays from the axis.

python -I contour_volume.py FILE. Needs numpy and scipy. Shares nothing with the charts of MILCA and TORAX.
"""
import pathlib
import sys

import numpy as np
from scipy.interpolate import RectBivariateSpline

lines = pathlib.Path(sys.argv[1]).read_text().splitlines()
nr, nz = map(int, lines[0].split()[-2:])
values, k = [], 1
while len(values) < 20 + 5*nr + nr*nz:
    values += [float(lines[k][i:i + 16]) for i in range(0, len(lines[k].rstrip()), 16)]
    k += 1
width, height, _, left, middle, r0, z0, axis, edge = values[:9]
r = np.linspace(left, left + width, nr)
z = np.linspace(middle - height/2, middle + height/2, nz)
spline = RectBivariateSpline(r, z, np.reshape(values[20 + 4*nr:20 + 4*nr + nr*nz], (nz, nr)).T)


def flux(d, c, s):
    """Normalised, 9 outside of the grid"""
    x, y = r0 + d*c, z0 + d*s
    inside = (x > r[0]) & (x < r[-1]) & (y > z[0]) & (y < z[-1])
    psi = spline.ev(np.clip(x, r[0], r[-1]), np.clip(y, z[0], z[-1]))
    return np.where(inside, (psi - axis)/(edge - axis), 9.0)


for level in (0.9, 0.99):
    for rays in (1000, 4000):
        t = 2*np.pi*np.arange(rays)/rays
        c, s = np.cos(t), np.sin(t)
        # First crossing, since the flux falls again beyond an X point
        low, step = np.zeros(rays), np.hypot(width, height)/4000
        moving = np.ones(rays, bool)
        while moving.any():
            moving &= flux(low + step, c, s) < level
            low[moving] += step
        high = low + step
        for _ in range(45):
            half = (low + high)/2
            outside = flux(half, c, s) > level
            high, low = np.where(outside, half, high), np.where(outside, low, half)
        x, y = r0 + low*c, z0 + low*s
        u = np.roll(x, -1)
        print(level, rays, abs(np.pi*np.sum((x*x + x*u + u*u)/3*(np.roll(y, -1) - y))))
