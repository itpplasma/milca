"""Growth of the 2/1 tearing mode with a bootstrap current: reference for the test reduced_mhd_tearing_neoclassical.

cylinder_growth.py     rates for the bootstrap currents 0, 0.1 and -0.1

Straight cylinder of radius 1, rates times R0/v_A, L = (1/r) d_r r d_r - m^2/r^2, F = m/q - n, j' the slope of the
axial current times R0, q = q0 (1 + (r/rq)^2), p0 = 1 - r^2, a = f = p = 0 at r = 1:

    g a   = F f + eta (L a + boot r p'),    g L f = -F L a + (m/r) j' a,
    g p   = (m/r) p0' f + chi L p - par F (F p - (m/r) p0' a).

chi and par/R0^2: heat diffusivity across and along B times R0. Chebyshev collocation in r.
"""
import numpy as np


def growth(n, m, tor, q0, rq, eta, boot, chi, par, guess):
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2, np.ones(n - 1), 2] * (-1.0) ** np.arange(n + 1)
    grid = np.tile(x, (n + 1, 1)).T
    d = np.outer(c, 1 / c) / (grid - grid.T + np.eye(n + 1))
    d, r = 2 * (d - np.diag(d.sum(1))), (1 + x) / 2
    diag, one = np.diag, np.eye(n + 1)
    inv = np.r_[1 / r[:-1], 1]  # the row of the axis becomes a condition below
    lap = d @ d + diag(inv) @ d - m**2 * diag(inv**2)
    s = (r / rq) ** 2
    f, slope, p0 = diag(m / (q0 * (1 + s)) - tor), -8 * r / (rq**2 * q0 * (1 + s) ** 3), diag(-2.0 * m * r * inv)
    a = np.block([[eta * lap, f, eta * boot * diag(r) @ d],
                  [-f @ lap + diag(m * inv * slope), 0 * one, 0 * one],
                  [par * f @ p0, p0, chi * lap - par * f @ f]])
    mass = np.kron(np.eye(3), one)
    mass[n + 1:2 * (n + 1), n + 1:2 * (n + 1)] = lap
    for k in range(3):
        for i in (k * (n + 1), k * (n + 1) + n):
            a[i], mass[i], a[i, i] = 0, 0, 1
    w = np.linalg.eigvals(np.linalg.solve(a - guess * mass, mass))
    return guess + 1 / w[np.argmax(abs(w))]


if __name__ == "__main__":
    for n in (60, 100):
        print(n, *("%.7e" % growth(n, 2, 1, 1.4, 0.7, 1e-3, b, 1e-3, 2.5, g).real
                   for b, g in ((0, 3e-3), (0.1, 4e-3), (-0.1, 1.5e-3))))
