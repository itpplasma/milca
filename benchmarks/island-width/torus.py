"""Width of the island in a circular torus from field lines, for the field that toroidal_evolution writes to
`field_file` (examples/stability/toroidal_tearing.nml).

    uv run --no-project --python 3.12 --with numpy,scipy python torus.py FIELD R0 M N

Lines start on the outboard side at 24 toroidal angles. A line belongs to the island if M theta - N phi stays within
one period. The width is given in rho, the root of the toroidal flux over its value at the edge, on the surfaces of the
axisymmetric part of the field.
"""
import sys

import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator, CubicSpline, RectBivariateSpline
from scipy.optimize import fsolve

NODES, TURNS, STEPS, INNER = 241, 60, 24, 0.985  # grid, turns and steps per turn of a line, last radius with points


def read(name, r0):
    """Toroidal mode numbers and splines [n][cos, sin][R, phi, Z] of the field."""
    with open(name) as file:
        modes = [int(k) for k in file.readline().split('n =')[1].split()]
    data = np.loadtxt(name)
    x = np.linspace(-1, 1, NODES)
    u, v = np.meshgrid(x, x, indexing='ij')
    shrink = np.minimum(1, INNER/np.maximum(np.hypot(u, v), 1e-9))
    values = CloughTocher2DInterpolator(data[:, :2] - [r0, 0], data[:, 3:])(u*shrink, v*shrink)
    return modes, [[[RectBivariateSpline(r0 + x, x, values[:, :, 6*k + 3*c + i]) for i in range(3)]
                    for c in range(2)] for k in range(len(modes))]


def field(modes, splines, r, z, phi):
    return sum(np.array([part.ev(r, z) for part in splines[k][c]])*(np.cos, np.sin)[c](n*phi)
               for k, n in enumerate(modes) for c in range(2) if n or not c)


def label(splines, r0, axis):
    """rho of the axisymmetric part of the field."""
    x = np.linspace(-1, 1, 1201)
    r = r0 + x
    middle = len(x)//2
    b_r, b_phi, b_z = (part(r, x) for part in splines[0][0])
    along = CubicSpline(x, r*b_z[:, middle]).antiderivative()(x)
    across = CubicSpline(x, -r[:, None]*b_r, axis=1).antiderivative()(x)
    flux = along[:, None] + across - across[:, [middle]]
    poloidal = RectBivariateSpline(r, x, flux)
    inside = np.hypot(*np.meshgrid(x, x)) <= 1
    distance = (flux - poloidal.ev(*axis))[inside]/(poloidal.ev(r0 + INNER, 0) - poloidal.ev(*axis))
    order = np.argsort(distance)
    toroidal = np.cumsum(b_phi[inside][order])
    return lambda r, z: np.sqrt(np.interp((poloidal.ev(r, z) - poloidal.ev(*axis))
                                          / (poloidal.ev(r0 + INNER, 0) - poloidal.ev(*axis)),
                                          distance[order], toroidal/toroidal[-1]))


def main(name, r0, m, n):
    modes, splines = read(name, r0)

    def slope(y, phi):
        b = field(modes, splines, y[0], y[1], phi)
        return y[0]*b[[0, 2]]/b[1]
    axis = fsolve(lambda x: [splines[0][0][0].ev(*x), splines[0][0][2].ev(*x)], [r0 + 0.1/r0, 0])
    distance, angles = np.linspace(0.3, 0.9, 241), 2*np.pi*np.arange(24)/24
    start, phi = (a.ravel() for a in np.meshgrid(axis[0] + distance, angles))
    y = np.array([start, axis[1] + 0*start])
    h = 2*np.pi/STEPS
    theta, last, low, high = 0*start, 0*start, 0*start, 0*start
    for step in range(TURNS*STEPS):
        k1 = slope(y, phi)
        k2 = slope(y + h/2*k1, phi + h/2)
        k3 = slope(y + h/2*k2, phi + h/2)
        y = y + h/6*(k1 + 2*k2 + 2*k3 + slope(y + h*k3, phi + h))
        phi = phi + h
        angle = np.arctan2(y[1] - axis[1], y[0] - axis[0])
        theta += (angle - last + np.pi) % (2*np.pi) - np.pi
        last = angle
        if step == 0:
            sense = np.sign(np.median(theta))
        if (step + 1) % STEPS == 0:
            helical = m*theta - sense*n*2*np.pi*(step + 1)/STEPS
            low, high = np.minimum(low, helical), np.maximum(high, helical)
    trapped = (high - low < 1.9*np.pi).reshape(len(angles), -1)
    rho = label(splines, r0, axis)(axis[0] + distance, axis[1] + 0*distance)
    widths = [np.ptp(rho[row]) + np.diff(rho).mean() if row.any() else 0 for row in trapped]
    best = int(np.argmax(widths))
    print(f'width {widths[best]:.4f} between rho = {rho[trapped[best]].min():.4f} and {rho[trapped[best]].max():.4f}, '
          f'distance of the lines {np.diff(rho).mean():.4f}')


if __name__ == '__main__':
    main(sys.argv[1], *(float(x) for x in sys.argv[2:5]))
