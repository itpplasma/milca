"""Fits in rho, beta, nu and q, which hold the measured confinement time themselves.

Usage: spurious.py [groups.csv]. Needs numpy and scipy.
tau B = rho^x1 beta^x2 nu^x3 q^x4 (shape) by least squares on ln of these variables puts the scatter e of ln tau on both
sides. For rows with the covariance T of the true variables and scatter s^2, d_fit = (T + s^2 a a')^-1 (T d + s^2 a (1 - a d)
/(1 - a d)) in the variables (1, a = exponents of tau in them). The fit in the inputs and its exact conversion do not
have this error. Orthogonal distance regression with the joint covariance (SciPy, ODRPACK) is the third way.
"""
import csv
import sys

import numpy as np
from scipy import odr

ROLES = ["I", "B", "n", "P", "R", "delta", "kappa", "eps", "M"]
I, B, N, P, R, _, K, E, M = np.eye(9)
T = P - N - 3 * R - 2 * E - K
Q = 2 * E + R + B + K - I
A = np.array([(M + T) / 2 - E - R - B, N + T - 2 * B, N + R + Q - 2 * T - 1.5 * E, Q])
OWN = np.array([0.5, 1.0, -2.0, 0.0])


def convert(b, used):
    """exponents of tau B in rho, beta, nu, q and the inputs `used` beyond them"""
    k = np.column_stack([(A + np.outer(OWN, b)).T, *(np.eye(9)[:, i] for i in used)])
    return np.linalg.lstsq(k, b + B, rcond=None)[0][:4]


def both(x, y, used, groups):
    """the two least-squares fits, with one level per group"""
    def centred(v):
        v = v.copy()
        for g in np.unique(groups):
            v[groups == g] -= v[groups == g].mean(0)
        return v
    direct = np.linalg.lstsq(centred(x), centred(y), rcond=None)[0]
    w = np.column_stack([x @ A.T + np.outer(y, OWN), x[:, used]])
    return direct, np.linalg.lstsq(centred(w), centred(y + x[:, 1]), rcond=None)[0][:4], centred(w), centred(y + x[:, 1])


rng = np.random.default_rng(20270101)
n, devices = 6000, 6
truth = np.array([-3.0, 0.0, -0.3, -1.4])
group = np.repeat(np.arange(devices), n // devices)
centre = rng.normal(0, 0.6, (devices, 9))
centre[:, 5:] = 0
x = centre[group] + rng.normal(0, 1, (n, 9)) * np.array([0.25, 0.2, 0.25, 0.35, 0.0, 0, 0, 0, 0])
d = 1 - OWN @ truth
b = (truth @ A - B) / d
print("synthetic, true exponents of rho, beta, nu, q:", truth)
print("scatter of ln tau | fit in the inputs, converted | fit in rho, beta, nu, q | its expected value")
for scatter in (0.0, 0.05, 0.1, 0.2):
    y = x @ b + rng.normal(0, scatter, n)
    used = []
    direct = np.linalg.lstsq(np.column_stack([x[:, :4], np.eye(devices)[group]]), y, rcond=None)[0][:4]
    full = np.zeros(9)
    full[:4] = direct
    # R does not vary inside the devices: its exponent is not fitted, the four others fix the four exponents
    converted = np.linalg.solve((A[:, :4] + np.outer(OWN, direct)).T, direct + B[:4])
    _, fitted, w, _ = both(x, y, used, group)
    exact = x @ b
    _, _, w0, t0 = both(x, exact, used, group)
    expected = np.linalg.solve(w0.T @ w0 / n + scatter**2 * np.outer(OWN, OWN), w0.T @ t0 / n + scatter**2 * OWN)
    print(f"{scatter:5.2f} |", *(f"{v:6.2f}" for v in converted), "|", *(f"{v:6.2f}" for v in fitted), "|",
          *(f"{v:6.2f}" for v in expected))
    if scatter == 0.1:
        # Errors of (rho, beta, nu, q, tau B) are all a multiple of that of ln tau. A small independent part
        # keeps the covariance regular
        joint = np.append(OWN, 1.0)
        cov = scatter**2 * np.outer(joint, joint) + 1e-6 * np.eye(5)
        _, _, wc, tc = both(x, y, used, group)
        fit = odr.ODR(odr.Data(np.vstack([wc.T, tc]), 1, we=1.0, wd=np.linalg.inv(cov)),
                      odr.Model(lambda p, z: p @ z[:4] - z[4], implicit=True), beta0=converted, maxit=400).run()
        print("      orthogonal distance with the joint covariance:", *(f"{v:6.2f}" for v in fit.beta))
if len(sys.argv) > 1:
    with open(sys.argv[1], newline="") as file:
        rows = list(csv.DictReader(file))
    names = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
    x = np.log(np.abs(np.array([[float(r[c]) for c in names] for r in rows])))
    y = np.log(np.array([float(r["TAUTH"]) for r in rows]))
    for text, group in (("all rows, one level", np.zeros(len(y))),
                        ("one level per device", np.unique([r["DEVICE"] for r in rows], return_inverse=True)[1])):
        used = [4, 5, 6, 7, 8]
        direct, fitted, _, _ = both(x, y, used, group)
        print(f"tokamak set, {text}: inputs, converted", *(f"{v:6.2f}" for v in convert(direct, used)),
              "| fit in rho, beta, nu, q", *(f"{v:6.2f}" for v in fitted))
