"""Stability boundary of relaxed regions against the tearing index in a cylinder.

Periodic cylinder of length 2 pi R0, R0 = 10, a = 1, no pressure,
q = q0 [1 + (r/0.81)^2], mode (2, 1), ideal wall at a. The plasma is divided into N + 1
relaxed regions on each side of a relaxed layer of width w around q = 2. Prints the q0
at which the lowest eigenvalue of the second variation of the energy vanishes, and the
q0 at which the tearing index of the continuous profile vanishes.

Run: uv run --with numpy --with scipy tearing_cylinder.py
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

R0, RQ, M, K = 10.0, 0.81, 2, -0.1


def pitch(r, q0):
    """B_theta/B_z"""
    return r / (R0 * q0 * (1 + (r / RQ) ** 2))


def integrate(f, a, b, y, tol=1e-11):
    return solve_ivp(f, (a, b), y, rtol=tol, atol=1e-14, method="DOP853").y[:, -1]


def relaxed_state(edges, q0):
    """mu of the regions and (B_theta, B_z) at their outer edges, q exact at every edge"""
    b, r, mus, fields = np.array([0.0, 1.0]), 0.0, [], []
    for edge in edges:

        def end(mu, r=r, edge=edge, b=b):
            def f(x, y):
                return [mu * y[1] - y[0] / x if x > 1e-9 else mu * y[1] / 2, -mu * y[0]]

            return integrate(f, r, edge, b)

        mu = brentq(
            lambda t, edge=edge: end(t)[0] / end(t)[1] - pitch(edge, q0),
            -1,
            2,
            xtol=1e-14,
        )
        b, r = end(mu), edge
        mus.append(mu)
        fields.append(b)
    return np.array(mus), np.array(fields)


def lowest(edges, q0):
    """Lowest eigenvalue of the second variation per area and squared displacement"""
    mus, fields = relaxed_state(edges, q0)
    n = len(edges) - 1
    # curl b = mu b for (r u, b_z), b_r = -u sin(m theta + k z)

    def march(i, a, b, y):
        def f(x, y):
            t = (M * y[1] - mus[i] * y[0]) / (x * K)
            return [-M * t - K * x * y[1], -K * y[0] / x - mus[i] * t]

        return integrate(f, a, b, y)

    def pressure(i, at, r, y):
        return (
            fields[at, 0] * (M * y[1] - mus[i] * y[0]) / (r * K) + fields[at, 1] * y[1]
        )

    tension = K * fields[:, 1] + M * fields[:, 0] / edges
    d = np.zeros((n, n))
    y = march(0, 1e-2, edges[0], [-M / (K - mus[0]), 1.0])
    d[0, 0] = -pressure(0, 0, edges[0], y) / (y[0] / edges[0]) * tension[0]
    for i in range(1, n + 1):
        r1, r2 = edges[i - 1], edges[i]
        a, b = march(i, r1, r2, [1.0, 0.0]), march(i, r1, r2, [0.0, 1.0])
        inner, outer = np.array([r1, -a[0] * r1 / b[0]]), np.array([0.0, r2 / b[0]])
        d[i - 1, i - 1] += pressure(i, i - 1, r1, inner) * tension[i - 1]
        if i == n:
            break
        s = np.sqrt(r1 / r2)
        d[i - 1, i] += pressure(i, i - 1, r1, outer) * tension[i] * s
        d[i, i - 1] -= (
            pressure(i, i, r2, inner[0] * a + inner[1] * b) * tension[i - 1] / s
        )
        d[i, i] -= pressure(i, i, r2, outer[1] * b) * tension[i]
    return np.linalg.eigvalsh((d + d.T) / 2)[0]


def tearing_index(q0, gap=1e-5):
    """Jump of the logarithmic derivative of r b_r across q = 2, from Newcomb's equation"""
    rs = RQ * np.sqrt(2 / q0 - 1)

    def slope(r):
        h = pitch(r, q0)
        return h / r - h * 2 * r / RQ**2 / (1 + (r / RQ) ** 2)

    def field(r):  # d ln B_z/dr
        h = pitch(r, q0)
        return -(h * slope(r) + h * h / r) / (1 + h * h)

    def newcomb(r, y):
        bz, bt = y[2], pitch(r, q0) * y[2]
        c, tension = (K * r) ** 2 + M**2, K * r * bz + M * bt
        f = tension**2 * r / c
        g = tension**2 * (c - 1) / (c * r)
        g += 2 * K**2 * r / c**2 * ((K * r * bz) ** 2 - (M * bt) ** 2)
        return [y[1] / f, g * y[0], field(r) * bz]

    def log_derivative(r, y):
        t = K * r + M * pitch(r, q0)
        f = t**2 * r / ((K * r) ** 2 + M**2) * y[2] ** 2
        return (K + M * slope(r)) / t + field(r) + y[1] / f / y[0]

    def side(start, stop, first):
        bz = np.exp(integrate(lambda r, _: [field(r)], rs, start, [0.0])[0])
        t = (K * start + M * pitch(start, q0)) * bz
        f = t**2 * start / ((K * start) ** 2 + M**2)
        y = [1.0, f * (M - 1) / start, bz] if first else [0.0, 1.0, bz]
        out = solve_ivp(
            newcomb, (start, stop), y, rtol=1e-12, atol=1e-30, method="LSODA"
        )
        return log_derivative(stop, out.y[:, -1])

    return side(1.0, rs + gap, False) - side(1e-3, rs - gap, True)


def main():
    print(f"tearing index zero at q0 = {brentq(tearing_index, 0.9, 1.1):.4f}")
    print("w  N  marginal q0")
    for w, counts in ((0.1, (16, 32)), (0.05, (32, 64)), (0.025, (64, 128))):
        for n in counts:

            def value(q0, w=w, n=n):
                rs = RQ * np.sqrt(2 / q0 - 1)
                inner = np.linspace(0, rs - w / 2, n + 1)[1:]
                return lowest(np.r_[inner, np.linspace(rs + w / 2, 1, n + 1)], q0)

            print(f"{w}  {n}  {brentq(value, 0.9, 1.1, xtol=1e-5):.4f}", flush=True)


if __name__ == "__main__":
    main()
