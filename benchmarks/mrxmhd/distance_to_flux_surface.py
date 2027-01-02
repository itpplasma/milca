#!/usr/bin/env python3
"""Distance of MILCA's W7-X interfaces to the flux surfaces of the coil field.

    distance_to_flux_surface.py SURFACES.npz --trace
    distance_to_flux_surface.py SURFACES.npz INPUT.toml.mrx

--trace follows lines of the coil field and finds by the secant method the surfaces
that enclose the toroidal fluxes of the two regions of w7x_vacuum.toml, 0.63 and
1.26 Wb. The second form prints the normal distance of each interface to its surface
and the largest harmonics (m, n) of the area swept between them, divided by the mean
length of the tangent.
"""
import sys

import numpy as np
from scipy.integrate import solve_ivp

from field_vs_biot_savart import NFP, field_cyl, w7x_field

PERIOD = 2 * np.pi / NFP
FLUXES, START, AXIS = (0.63, 1.26), (6.094, 6.154), 5.949    # outboard radii at phi = 0 (m)
PLANES, TURNS, M, N = 32, 300, 20, 14


def line(field, r, periods, planes=1):
    def slope(phi, y):
        b = field_cyl(field, y[:1], np.array([phi]), y[1:])[0]
        return y[0] * b[[0, 2]] / b[1]

    times = np.arange(periods * planes) * PERIOD / planes
    return solve_ivp(slope, [0, periods * PERIOD], [r, 0.0], method="DOP853", rtol=1e-10, atol=1e-11, t_eval=times).y


def flux(field, r, harmonics=24, points=220):
    """Toroidal flux of the surface through (r, 0): circulation of the vector potential at phi = 0."""
    y = line(field, r, points)
    step = np.diff(np.unwrap(np.arctan2(y[1], y[0] - AXIS)))
    s = np.arange(1, points) / points
    weight = np.exp(-1 / (s * (1 - s)))    # the mean rotation converges fast with smooth ends
    angle = np.sum(weight * step) / np.sum(weight) * np.arange(points)
    k = np.arange(-harmonics, harmonics + 1)

    def series(t, d=0):
        c, sn = np.cos(np.outer(t, k)), np.sin(np.outer(t, k))
        return np.where(k >= 0, -k * sn if d else c, k * c if d else sn)

    c = np.linalg.lstsq(series(angle), y.T, rcond=1e-12)[0]
    t = 2 * np.pi * np.arange(512) / 512
    (x, z), (xt, zt) = (series(t) @ c).T, (series(t, 1) @ c).T
    field.set_points(np.ascontiguousarray(np.c_[x, 0 * x, z]))
    a = field.A()
    return abs(2 * np.pi * np.mean(a[:, 0] * xt + a[:, 2] * zt))


def trace(path):
    field, out = w7x_field(0.0), {}
    for i, (target, r0) in enumerate(zip(FLUXES, START), 1):
        r1, f0 = r0 + 0.004, flux(field, r0) - target
        f1 = flux(field, r1) - target
        for _ in range(6):
            if abs(f1) < 1e-7:
                break
            r0, f0, r1 = r1, f1, r1 - f1 * (r1 - r0) / (f1 - f0)
            f1 = flux(field, r1) - target
        print(f"surface {i}: R = {r1:.6f} m, flux {f1 + target:.7f} Wb", flush=True)
        out[f"surface{i}"] = line(field, r1, TURNS, PLANES)
    np.savez(path, **out)


def distance(points, k):
    phi = np.arange(points.shape[1]) * PERIOD / PLANES
    m, n, rc, zs = k[:, 1], NFP * k[:, 2], k[:, 3], k[:, 4]

    def surface(t):
        a = np.outer(t, m) - np.outer(phi, n)
        c, s = np.cos(a), np.sin(a)
        return c @ rc, s @ zs, -s @ (m * rc), c @ (m * zs), -c @ (m * m * rc), -s @ (m * m * zs)

    # foot of the normal (Z_theta, -R_theta) through each point, from the closest of 200 angles
    best, t = np.full(phi.size, np.inf), np.zeros(phi.size)
    for g in 2 * np.pi * np.arange(200) / 200:
        r, z = surface(np.full(phi.size, g))[:2]
        d = np.hypot(r - points[0], z - points[1])
        t[d < best] = g
        best = np.minimum(best, d)
    xi = np.zeros(phi.size)
    for _ in range(12):
        r, z, rt, zt, rtt, ztt = surface(t)
        f, g = r + xi * zt - points[0], z - xi * rt - points[1]
        a, b, c, d = rt + xi * ztt, zt, zt - xi * rtt, -rt
        det = a * d - b * c
        t, xi = t - (d * f - b * g) / det, xi - (a * g - c * f) / det
    length = np.hypot(*surface(t)[2:4])
    modes = [(0, q) for q in range(N + 1)] + [(p, q) for p in range(1, M + 1) for q in range(-N, N + 1)]
    basis = np.array([np.cos(p * t - NFP * q * phi) for p, q in modes]).T
    swept = np.linalg.lstsq(basis, xi * length**2 / length.mean(), rcond=1e-10)[0]
    return xi * length, sorted(zip(swept, modes), key=lambda v: -abs(v[0]))[:6]


def main():
    path, arg = sys.argv[1:3]
    if arg == "--trace":
        trace(path)
        return
    surfaces, mrx = np.load(path), np.loadtxt(arg)
    for i in (1, 2):
        d, largest = distance(surfaces[f"surface{i}"], mrx[mrx[:, 0] == i])
        print(f"interface {i}: distance rms {1e3 * np.sqrt(np.mean(d**2)):.3f} max {1e3 * abs(d).max():.2f} mm, "
              + " ".join(f"({m},{n}) {1e3 * c:.3f}" for c, (m, n) in largest))


if __name__ == "__main__":
    main()
