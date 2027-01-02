"""Exponent of beta in the rows of the devices that also measured it in dedicated scans.

Usage: beta_inside.py groups.csv DB5.2.3.csv. Inside one device the exponents of current, field, density and power determine
those of rho, beta, nu and q (docs/scaling-laws.md, equation 7). Least squares with one level per wall and divertor, without and with
the published error of the power (equation 5: tau = W/P, so the error enters tau with the other sign), and with the fuelling
rate as one more input on the rows that have it. Errors: 68 % of 1000 draws of the discharges. Other errors of tau need no correction.
"""
import csv
import sys

import numpy as np

INPUTS = ["IP", "BT", "NEL", "PLTH"]
SHAPE = ["DELTA1", "KAPPAA", "EPS", "RGEO", "MEFF"]
# ln of rho, beta, nu, q as powers of current, field, density, power at fixed size and shape, and of tau
POWERS = np.array([[0, -1, -0.5, 0.5], [0, -2, 0, 1], [-1, 1, 3, -2], [-1, 1, 0, 0]], float)
OWN = np.array([0.5, 1, -2, 0])
SCANS = {"D3D": "0.03 +- 0.11", "JET": "-0.01 +- 0.11, 0.1 +- 0.4, -1.2 +- 0.6", "AUG": "-0.9"}


def dimensionless(b):
    return np.linalg.solve(POWERS.T + np.outer(b, OWN), b + [0, 1, 0, 0])


# The printed form of IPB98(y,2): rho^-2.70 beta^-0.90 nu^-0.01 q^-3.0
assert np.allclose(dimensionless(np.array([0.93, 0.15, 0.41, -0.69])), [-2.70, -0.90, -0.01, -3.0], atol=0.01)


def fit(rows, fuelling, error):
    x = np.log(np.abs([[float(r[c]) for c in INPUTS + SHAPE] + [r["fuel"]] * fuelling for r in rows]))
    y = np.log([float(r["TAUTH"]) for r in rows])
    use = [k for k in range(x.shape[1]) if k < 4 or x[:, k].std() > 0.01]
    both = np.column_stack([x[:, use], y])
    level = np.eye(99)[np.unique([r["level"] for r in rows], return_inverse=True)[1]]
    level = level[:, level.any(0)]
    shot = np.unique([r["DISCHARGE"] for r in rows], return_inverse=True)[1]
    noise, shared = np.zeros((len(use), len(use))), np.zeros(len(use))
    noise[3, 3], shared[3] = error**2, -(error**2)

    def exponents(w):
        z = both - level @ ((level.T * w) @ both / (level.T @ w)[:, None])
        c = (z.T * w) @ z / w.sum()
        return dimensionless(np.linalg.solve(c[:-1, :-1] - noise, c[:-1, -1] - shared)[:4])

    draw, n = np.random.default_rng(1), shot.max() + 1
    draws = [exponents(np.bincount(draw.integers(0, n, n), minlength=n)[shot] + 1e-9)[1] for _ in range(1000)]
    return exponents(np.ones(len(y)))[1], *np.percentile(draws, [16, 84])


with open(sys.argv[2], newline="") as file:
    full = {(r["TOK"], r["SHOT"], r["TIME"]): r for r in csv.DictReader(file)}
with open(sys.argv[1], newline="") as file:
    table = list(csv.DictReader(file))
for r in table:
    other = full.get((r["TOK"], r["SHOT"], r["TIME"]), {})
    r["level"] = r["TOK"] + other.get("DIVNAME", "")
    r["fuel"] = float(other.get("FUELRATE") or 0)
print("| Device | rows | scans | rows alone | error of the power 12 % | fuelling held | both |\n|---|---|---|---|---|---|---|")
for device, scan in SCANS.items():
    rows = [r for r in table if r["DEVICE"] == device]
    known = [r for r in rows if r["fuel"] > 0]
    for chosen in (rows, known):
        if len(chosen) < 100:
            continue
        cases = [(False, 0), (False, 0.12)] + [(True, 0), (True, 0.12)] * (chosen is known)
        cells = ["{:.2f} ({:.2f} to {:.2f})".format(*fit(chosen, *c)) for c in cases] + ["", ""]
        print(f"| {device} | {len(chosen)} | {scan} | " + " | ".join(cells[:4]) + " |")
