"""Growth rate of a tearing mode in a cylinder as the time advance of M3D-C1 gives it, without the error of its mesh.

    cylinder_tearing_steps.py [NAME=VALUE ...]

Full MHD with resistivity eta and viscosity nu on Chebyshev points in r. Units: minor radius, axial field on the
wall and Alfven time. The mode is exp(i (m theta + n z/R0)), q = q0 (1 + (r^2/q2)^q4)^(1/q4) as for itaylor = 26 in
M3D-C1. The wall is ideal, without slip. R0, eta and nu are those of the W7-A tearing mode.

With the force F(B, p), the induction C(v), the operator L = F C of ideal MHD and the weight th (thimp) a step solves
  split     (isplitstep = 1, imp_mod = 0)  (1 - th dt nu N - th^2 dt^2 L) v+ = (1 + (1-th) dt nu N + th (1-th) dt^2 L) v + dt F
  caramana  (isplitstep = 1, imp_mod = 1)  (1 - th dt nu N - th^2 dt^2 L) v+ = (1 + (1-th) dt nu N - th^2 dt^2 L) v + dt F
then B and p with v+. unsplit solves for all at once. Prints the rate of each and its error.
"""
import sys

import numpy as np
import scipy.linalg as sl
from cylinder_tearing import chebyshev
from scipy.integrate import solve_ivp

CASE = dict(R0=19.2, q0=1.2, q2=0.4, q4=2.0, m=2, n=-1, eta=4.07e-6, nu=2.64e-7, p=1e-6, points=100, guess=3e-4)
GAMMA_AD = 5 / 3


def equilibrium(r, c):
    """B_theta, B_z, j_theta and j_z of the field without pressure gradient."""
    def pitch(r):                                    # B_theta/(r B_z) and its derivative
        x = (r * r / c["q2"]) ** c["q4"]
        q = c["q0"] * (1 + x) ** (1 / c["q4"])
        return 1 / (q * c["R0"]), -2 * x / (1 + x) / np.maximum(r, 1e-30) / (q * c["R0"])

    def slope(r, bz):
        h, dh = pitch(r)
        return -bz * r * h * (2 * h + r * dh) / (1 + (r * h) ** 2)

    bz = solve_ivp(slope, [1, 0], [1.0], rtol=1e-12, atol=1e-14, dense_output=True).sol(r)[0]
    h, dh = pitch(r)
    return r * h * bz, bz, -slope(r, bz), bz * (2 * h + r * dh) + r * h * slope(r, bz)


def operators(c):
    """dv/dt = nu N v + F B + G p, dB/dt = C v + eta E B, dp/dt = P v on points that cluster around the resonance."""
    n, n1 = c["points"], c["points"] + 1
    d, x = chebyshev(n)
    rs = np.sqrt(c["q2"] * ((abs(c["m"] / c["n"]) / c["q0"]) ** c["q4"] - 1) ** (1 / c["q4"]))
    width, ends = 0.12, np.arcsinh((np.array([0, 1]) - rs) / 0.12)
    t = ends[0] + (ends[1] - ends[0]) * (1 + x) / 2
    r = np.clip(rs + width * np.sinh(t), 1e-30, 1)
    d = d / (width * np.cosh(t) * (ends[1] - ends[0]) / 2)[:, None]
    m, k = c["m"], c["n"] / c["R0"]
    one, zero = np.eye(n1), np.zeros((n1, n1))
    inv = np.diag(np.where(r < 1e-20, 1, 1 / r))
    bt, bz, jt, jz = (np.diag(a) for a in equilibrium(r, c))

    def curl(a):
        return [1j * m * inv @ a[2] - 1j * k * a[1], 1j * k * a[0] - d @ a[2], inv @ a[1] + d @ a[1] - 1j * m * inv @ a[0]]

    def cross(a, b):
        return [a[1] @ b[2] - a[2] @ b[1], a[2] @ b[0] - a[0] @ b[2], a[0] @ b[1] - a[1] @ b[0]]

    def grad(s):
        return [d @ s, 1j * m * inv @ s, 1j * k * s]

    u = [np.hstack([one if j == i else zero for j in range(3)]) for i in range(3)]
    field, current, j1 = [zero, bt, bz], [zero, jt, jz], curl(u)
    div = d @ u[0] + inv @ u[0] + 1j * m * inv @ u[1] + 1j * k * u[2]
    lap = d @ d + inv @ d - m * m * inv @ inv - k * k * one
    laplacian = [lap @ u[0] - inv @ inv @ u[0] - 2j * m * inv @ inv @ u[1],
                 lap @ u[1] - inv @ inv @ u[1] + 2j * m * inv @ inv @ u[0], lap @ u[2]]
    return dict(N=np.vstack(laplacian) + np.vstack(grad(div)),
                F=np.vstack(cross(current, u)) - np.vstack(cross(field, j1)), G=-np.vstack(grad(one)),
                C=-np.vstack(curl(cross(field, u))), E=-np.vstack(curl(j1)), P=-GAMMA_AD * c["p"] * div, j1=j1)


def growth_rate(o, c, scheme, dt=0.0, th=1.0):
    """Growth rate of the fastest mode near the guess, from S (u+ - u)/dt = A u."""
    n1 = c["points"] + 1
    n3, nu, eta = 3 * n1, c["nu"], c["eta"]
    a = np.block([[nu * o["N"], o["F"], o["G"]], [o["C"], eta * o["E"], np.zeros((n3, n1))],
                  [o["P"], np.zeros((n1, n3 + n1))]]).astype(complex)
    s = np.eye(7 * n1, dtype=complex)
    if scheme == "unsplit":
        s -= th * dt * a
    elif scheme != "exact":
        ideal, late = o["F"] @ o["C"] + o["G"] @ o["P"], 1.0 if scheme == "caramana" else th
        s[:n3, :n3] -= th * dt * nu * o["N"] + th**2 * dt**2 * ideal
        s[n3:2 * n3, n3:2 * n3] -= th * dt * eta * o["E"]
        s[n3:2 * n3, :n3] -= late * dt * o["C"]
        s[2 * n3:, :n3] -= late * dt * o["P"]
        if scheme == "split":
            a[:n3, :n3] += th * dt * ideal

    def condition(row, values, offset):
        a[row], s[row] = 0, 0
        a[row, offset:offset + len(values)] = values

    for i in range(7):
        condition(i * n1 + n1 - 1, [1], i * n1 + n1 - 1)       # the axis
    for i in range(4):
        condition(i * n1, [1], i * n1)                         # no flow and no normal field on the wall
    condition(4 * n1, o["j1"][2][0], n3)                       # no tangential electric field
    condition(5 * n1, o["j1"][1][0], n3)
    w = sl.eigvals(sl.lu_solve(sl.lu_factor(a - c["guess"] * s), s))
    rates = c["guess"] + 1 / w[np.argsort(-abs(w))[:4]]
    rate = rates[np.argmax(rates.real)].real
    return np.log1p(dt * rate) / dt if dt else rate


if __name__ == "__main__":
    case = dict(CASE)
    for arg in sys.argv[1:]:
        name, value = arg.split("=")
        case[name] = type(CASE[name])(float(value))
    ops = operators(case)
    exact = growth_rate(ops, case, "exact")
    finer = dict(case, points=int(1.4 * case["points"]))
    print(f"exact {exact:.5e}, with {finer['points']} points {growth_rate(operators(finer), finer, 'exact'):.5e}")
    print("scheme    thimp  " + "  ".join(f"dt = {dt:<12g}" for dt in (80, 40, 20, 10, 5)))
    for scheme, th in (("split", 1.0), ("split", 0.6), ("caramana", 1.0), ("caramana", 0.6), ("unsplit", 0.6)):
        rates = [growth_rate(ops, case, scheme, dt, th) for dt in (80, 40, 20, 10, 5)]
        print(f"{scheme:9s} {th:4.1f}  " + "  ".join(f"{g:.3e} {100 * (g / exact - 1):5.1f} %" for g in rates), flush=True)
