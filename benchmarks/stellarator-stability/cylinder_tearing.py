"""Visco-resistive full-MHD growth rate of exp(i (2 theta - z/R0)) in a cylinder of radius 1 m.

    cylinder_tearing.py R0 VISCOSITY [PRESSURE] [slip]     (m, m^2/s, Pa)

The straight counterpart of the circular torus of tokamak_vmecpp.py: B_z = 0.65 T on the wall, axial
current proportional to 1 - psi/psi_edge, q = 1.106 on the axis, uniform density and pressure, no slip on
an ideal wall. Chebyshev collocation in r for (v, B1, p1), generalized eigenvalue
problem by shift and invert. With slip the wall has zero vorticity instead, the condition of JOREK. Independent of MILCA and M3D-C1. Prints 1/s for two resolutions.
"""
import sys

import numpy as np
import scipy.linalg as sl
from scipy.special import j0, j1, jn_zeros

MU0 = 4e-7 * np.pi
B0, Q0, DENSITY, RESISTIVITY, GAMMA_AD = 0.65, 1.106, 3.344e-7, 5e-5, 5 / 3
M, N = 2, -1
UNIT = np.sqrt(MU0 * DENSITY)  # 1/s in units of the Alfven time at 1 T over 1 m


def equilibrium(r, r0):
    """B_theta, B_z and the force-free current, psi ~ J0(k r)."""
    k = jn_zeros(0, 1)[0]
    c = 2 * B0 / (Q0 * r0 * k)
    bt, jz = c * j1(k * r), c * k * j0(k * r)
    bz = np.sqrt(B0**2 - c**2 * (1 - j0(k * r) ** 2))
    return bt, bz, bt * jz / bz, jz


def chebyshev(n):
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2, np.ones(n - 1), 2] * (-1.0) ** np.arange(n + 1)
    grid = np.tile(x, (n + 1, 1)).T
    d = np.outer(c, 1 / c) / (grid - grid.T + np.eye(n + 1))
    return d - np.diag(d.sum(1)), x


def growth_rate(n, r0, viscosity, pressure, guess, slip=False):
    """Growth rate in 1/s, the eigenvalue nearest to guess."""
    eta, nu, p = RESISTIVITY / MU0 * UNIT, viscosity * UNIT, MU0 * pressure
    d, x = chebyshev(n)
    r, d = (1 + x) / 2, 2 * d
    r[-1] = 1e-30
    k, n1 = N / r0, n + 1
    one, zero = np.eye(n1), np.zeros((n1, n1))
    inv = np.diag(1 / np.where(r < 1e-20, 1, r))
    bt, bz, jt, jz = (np.diag(a) for a in equilibrium(r, r0))

    def curl(a):
        return [1j * M * inv @ a[2] - 1j * k * a[1], 1j * k * a[0] - d @ a[2],
                inv @ a[1] + d @ a[1] - 1j * M * inv @ a[0]]

    def times(a, b):  # the equilibrium factor is the square, diagonal one
        return a @ b if a.shape[1] == n1 else b @ a

    def cross(a, b):
        return [times(a[1], b[2]) - times(a[2], b[1]), times(a[2], b[0]) - times(a[0], b[2]),
                times(a[0], b[1]) - times(a[1], b[0])]

    def unknown(i):
        return np.hstack([one if j == i else zero for j in range(7)])

    v, b, p1 = [unknown(i) for i in range(3)], [unknown(i) for i in range(3, 6)], unknown(6)
    field, current = [zero, bt, bz], [zero, jt, jz]
    j = curl(b)
    force = [s + t for s, t in zip(cross(j, field), cross(current, b))]
    div = d @ v[0] + inv @ v[0] + 1j * M * inv @ v[1] + 1j * k * v[2]
    lap = d @ d + inv @ d - M * M * inv @ inv - k * k * one
    vlap = [lap @ v[0] - inv @ inv @ v[0] - 2j * M * inv @ inv @ v[1],
            lap @ v[1] - inv @ inv @ v[1] + 2j * M * inv @ inv @ v[0], lap @ v[2]]

    def grad(q):
        return [d @ q, 1j * M * inv @ q, 1j * k * q]

    # viscous force nu (lap v + grad div v), in M3D-C1 amu = amuc
    rows = [f - g + nu * (lv + gd) for f, g, lv, gd in zip(force, grad(p1), vlap, grad(div))]
    rows += curl([e - eta * c for e, c in zip(cross(v, field), j)])
    rows.append(-GAMMA_AD * p * div)
    a, mass = np.vstack(rows).astype(complex), np.eye(7 * n1, dtype=complex)

    def condition(i, row):
        a[i], mass[i] = row, 0

    for i, u in enumerate(v + b):
        condition(i * n1 + n, u[n])        # the axis
    condition(0, v[0][0])
    condition(n1, curl(v)[2][0] if slip else v[1][0])
    condition(2 * n1, curl(v)[1][0] if slip else v[2][0])
    condition(3 * n1, b[0][0])             # ideal wall
    condition(4 * n1, j[2][0])
    condition(5 * n1, j[1][0])
    condition(6 * n1 + n, p1[n])
    shift = guess * UNIT
    w = np.linalg.eigvals(sl.lu_solve(sl.lu_factor(a - shift * mass), mass))
    return (shift + 1 / w[np.argmax(abs(w))]).real / UNIT


if __name__ == "__main__":
    r0, nu = float(sys.argv[1]), float(sys.argv[2])
    p = float(sys.argv[3]) if len(sys.argv) > 3 else 0.08
    slip = len(sys.argv) > 4 and sys.argv[4] == "slip"
    for n in (80, 120):
        print(f"R0 {r0:g} m, viscosity {nu:g} m^2/s, N {n}: {growth_rate(n, r0, nu, p, 6e3 / r0, slip):.3f} 1/s")
