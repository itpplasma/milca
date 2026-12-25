"""Growth rate gamma tau_A of the external kink (2, 1) of a straight cylinder with a resistive wall.

cylinder_wall_kink.py R0 TAU [THICKNESS ROUT]
R0: length over 2 pi (m), TAU: tau_w/tau_A, THICKNESS of the wall (m, 0: thin), ROUT: radius of an ideal
outer boundary (m, 0: none).

Plasma of radius 0.8825 m with uniform density, current and B_z, so that pressure balances the pinch, q = 1.1,
incompressible. Vacuum around it, wall at 1.2 m. With B_theta = c r, the wave number k, F = 2 c - k,
D = F^2 + mu_0 rho gamma^2 and kappa^2 = k^2 (1 - 4 c^2 F^2/D^2) the perturbed total pressure is
I_2(kappa r) and the radial displacement -(D p' + 4 c F p/r)/(D^2 - 4 c^2 F^2). On the edge p equals
B_0.b of the vacuum field b, which is curl free outside the wall and obeys the diffusion equation inside it.
"""
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import iv, ivp, kv, kvp

M, A, Q, WALL = 2, 0.8825, 1.1, 1.2


def vacuum(k, g, sigma, thickness, rout):
    # chi/chi' at the plasma edge for b = grad chi. slope: r psi'/psi of psi = r b_r, continuous
    # across a wall of finite thickness, where psi obeys the modified Bessel equation.
    def flux(f, df, r):
        chi, dchi = f(M, k * r), k * df(M, k * r)
        return dchi, r * (k * k + (M / r) ** 2) * chi

    def slope(c, r):
        (i, di), (n, dn) = flux(iv, ivp, r), flux(kv, kvp, r)
        return (c[0] * di + c[1] * dn) / (c[0] * i + c[1] * n)

    c = (1.0, -ivp(M, k * rout) / kvp(M, k * rout)) if rout > 0 else (0.0, 1.0)
    if thickness > 0:
        r, end = WALL - thickness / 2, WALL + thickness / 2
        w = np.sqrt(g * sigma / thickness + k * k)
        i, n = iv(M, w * end), kv(M, w * end)
        di, dn = w * end * ivp(M, w * end), w * end * kvp(M, w * end)
        s = slope(c, end)
        b = -(di - s * i) / (dn - s * n)
        s = w * r * (ivp(M, w * r) + b * kvp(M, w * r)) / (iv(M, w * r) + b * kv(M, w * r))
    else:
        r = WALL
        s = slope(c, r) - g * sigma * r
    (i, di), (n, dn) = flux(iv, ivp, r), flux(kv, kvp, r)
    b = -(di - s * i) / (dn - s * n)
    return (iv(M, k * A) + b * kv(M, k * A)) / (k * (ivp(M, k * A) + b * kvp(M, k * A)))


def rate(r0, tau, thickness=0.0, rout=0.0):
    k, c = 1 / r0, 1 / (Q * r0)
    f = M * c - k
    sigma = 2 * tau * r0 / WALL  # mu_0 times conductivity times thickness, in 1/v_A

    def edge(x):
        g = x / r0
        d = f * f + g * g
        kappa = np.sqrt(complex(k * k * (1 - (2 * c * f / d) ** 2)))
        p, dp = iv(M, kappa * A), kappa * ivp(M, kappa * A)
        det = d * d - (2 * c * f) ** 2
        return (det - f * f * vacuum(k, g, sigma, thickness, rout) * (d * dp / p + 2 * c * f * M / A)).real

    # The fastest mode is the largest root below the rate without a wall. det has no zero there.
    x = np.geomspace(0.38, 1e-2 / tau, 2000)
    v = [edge(t) for t in x]
    first = next(i for i in range(len(x) - 1) if v[i] * v[i + 1] < 0)
    return brentq(edge, x[first + 1], x[first], xtol=1e-14)


if __name__ == "__main__":
    print(f"{rate(*map(float, sys.argv[1:])):.5e}")
