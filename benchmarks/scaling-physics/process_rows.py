"""Calculated mean with a Gaussian process, each device left out, from the covariance matrix of all rows in NumPy and SciPy.

Usage: process_rows.py TABLE.csv {features|full} [ROWS]. TABLE.csv: output of transport_mean. ROWS: at most this number of rows
per device, the first ones by the SHA-1 of their discharge, written to TABLE-ROWS.csv for scaling_law. The cost is the cube of the
number of rows, 666 rows (60 per device) take 6 min on 32 cores.
features: the sum of features of equation (9) in docs/scaling-laws.md, full: the process itself. Shares data, priors and equation
with MILCA, no code.
"""
import csv
import hashlib
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np
from scipy.linalg import cho_solve, solve_triangular
from scipy.optimize import brentq, minimize
from scipy.special import gammaln
from scipy.stats import norm

INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
AMPLITUDES, LENGTHS, DRAWS = (0.1, 0.3), (1.0, 2.0), 4000
path, kind = sys.argv[1:3]
with open(path, newline="") as file:
    lines = file.read().splitlines()
rows = list(csv.DictReader(lines))
if len(sys.argv) > 3:
    most, taken, chosen = int(sys.argv[3]), Counter(), []
    for i in sorted(range(len(rows)), key=lambda i: hashlib.sha1(rows[i]["DISCHARGE"].encode()).hexdigest()):
        if taken[rows[i]["DEVICE"]] < most:
            taken[rows[i]["DEVICE"]] += 1
            chosen.append(i)
    chosen.sort()
    rows = [rows[i] for i in chosen]
    path = path.replace(".csv", f"-{most}.csv")
    with open(path, "w") as file:
        file.write("\n".join([lines[0]] + [lines[i + 1] for i in chosen]) + "\n")
x = np.log(np.abs(np.array([[float(r[c]) for c in INPUTS] for r in rows])))
changes = np.array([[float(r[c]) for c in r if c and c.startswith("S_")] for r in rows])
offset = np.log([float(r["TAUSIM"]) for r in rows])
y = np.log([float(r["TAUTH"]) for r in rows]) - offset
kinds = {c: np.array([r[c] for r in rows]) for c in ("CLASS", "DEVICE", "TOK", "DISCHARGE")}
names = sorted(set(kinds["DEVICE"]))
# Equation (6) with the calculated confinement time, constants drop out
current, field, density, power, major, _, kappa, eps, mass = x.T
temperature = offset + power - density - 3 * major - 2 * eps - kappa
q = 2 * eps + major + field + kappa - current
v = np.stack([(mass + temperature) / 2 - eps - major - field, density + temperature - 2 * field,
              density + major + q - 2 * temperature - 1.5 * eps, q, kappa, eps], 1)
v = (v - v.mean(0)) / v.std(0)


def process(length):
    """Covariance between all rows, and the variance that the features leave"""
    k = np.exp(-0.5 * ((v[:, None] - v[None]) ** 2).sum(-1) / length**2)
    if kind == "full":
        return k, np.zeros(len(k))
    left, phi = np.ones(len(k)), []
    while len(phi) < 500 and left.max() > 0.05:
        i = left.argmax()
        column = (k[:, i] - sum(f * f[i] for f in phi)) / np.sqrt(left[i])
        phi.append(column)
        left = np.maximum(left - column**2, 0)
        left[i] = 0
    return np.array(phi).T @ np.array(phi), left


def centred(k, inside):
    """Covariance of the deviations from the mean over the rows `inside`"""
    m = k[:, inside].mean(1)
    return k - m[:, None] - m[None] + m[inside].mean()


def ln_half_t(t):
    r = (np.exp(t) / 0.5) ** 2
    return (np.log(4 / (np.sqrt(3) * np.pi * 0.5)) - 2 * np.log1p(r / 3) + t).sum(), 1 - 4 * r / (3 + r)


def left_out(case):
    """ln evidence, and the normal distributions of the mean ln tau of the device left out, one for each draw"""
    name, amplitude, length = case
    inside, out = kinds["DEVICE"] != name, kinds["DEVICE"] == name
    k, rest = process(length)
    s = changes - changes[inside].mean(0)
    common = 25 + s @ s.T + amplitude**2 * centred(k, inside)
    same = {c: (g[:, None] == g[None]).astype(float) for c, g in kinds.items()}
    same = {c: m[np.ix_(inside, inside)] for c, m in same.items()}
    groups, n = kinds["DEVICE"][inside], inside.sum()
    parts = [same["CLASS"], same["DEVICE"]]
    for i in range(9):
        d = x[inside, i] - np.array([x[kinds["DEVICE"] == g, i].mean() for g in groups])
        parts.append(same["DEVICE"] * np.outer(d, d))
    parts += [same["TOK"], np.eye(n), same["DEVICE"] * same["TOK"] * same["DISCHARGE"]]
    data, known = y[inside], common[np.ix_(inside, inside)]

    def density(t, slope=False):
        cov = known.copy()
        for w, p in zip(np.exp(2 * t), parts):
            cov += w * p
        low = np.linalg.cholesky(cov)
        z = solve_triangular(low, data, lower=True)
        prior, g = ln_half_t(t)
        f = prior - 0.5 * (z @ z + n * np.log(2 * np.pi)) - np.log(np.diag(low)).sum()
        if not slope:
            return f, low, z
        alpha, inverse = solve_triangular(low.T, z), cho_solve((low, True), np.eye(n))
        return f, g + np.array([w * (alpha @ p @ alpha - (inverse * p).sum()) for w, p in zip(np.exp(2 * t), parts)])

    best = None
    for start in (0.02, 0.1, 0.5):
        found = minimize(lambda t: [-u for u in density(t, True)], np.full(len(parts), np.log(start)), jac=True,
                         method="L-BFGS-B", bounds=[(-9, 3)] * len(parts), options={"ftol": 1e-13, "gtol": 1e-5})
        if best is None or found.fun < best.fun:
            best = found
    mode, step, size = best.x, 1e-4, len(parts)
    hessian = np.array([(density(mode - step * e, True)[1] - density(mode + step * e, True)[1]) / (2 * step) for e in np.eye(size)])
    scale = np.linalg.cholesky(np.linalg.inv((hessian + hessian.T) / 2))
    # Importance sampling from a Student distribution with 5 degrees of freedom, repeated about the points found
    rng = np.random.default_rng(1)
    shared = len(set(kinds["DISCHARGE"][out]))
    to_inside = common[np.ix_(out, inside)].mean(0)
    own = common[np.ix_(out, out)].mean() + amplitude**2 * rest[out].mean()
    of_class = (kinds["CLASS"][inside] == kinds["CLASS"][out][0]).astype(float)
    for last in (False, True):
        noise = rng.standard_normal((DRAWS, size)) / np.sqrt(rng.chisquare(5, DRAWS) / 5)[:, None]
        points = mode + noise @ scale.T
        weight, mean, variance = np.empty(DRAWS), np.empty(DRAWS), np.empty(DRAWS)
        for j, t in enumerate(points):
            try:
                f, low, z = density(t)
            except np.linalg.LinAlgError:  # a standard deviation of e^10 in the tail of the proposal
                weight[j], mean[j], variance[j] = -np.inf, 0, 1
                continue
            weight[j] = f + 0.5 * (5 + size) * np.log1p((noise[j] ** 2).sum() / 5)
            w = np.exp(2 * t)
            c = solve_triangular(low, to_inside + w[0] * of_class, lower=True)
            mean[j] = c @ z
            variance[j] = own + w[0] + w[1] + w[11] - c @ c + w[12] / out.sum() + w[13] / shared
        top = weight.max()
        weight = np.exp(weight - top)
        evidence = top + np.log(weight.mean()) + np.log(np.diag(scale)).sum() \
            - gammaln((5 + size) / 2) + gammaln(2.5) + size / 2 * np.log(5 * np.pi)
        weight /= weight.sum()
        if not last:
            mode = weight @ points
            scale = np.linalg.cholesky(((points - mode) * weight[:, None]).T @ (points - mode))
    return case, evidence, 1 / (weight**2).sum(), weight, mean + offset[out].mean(), variance


if __name__ == "__main__":
    cases = [(name, a, l) for name in names for a in AMPLITUDES for l in LENGTHS]
    with Pool() as pool:
        results = pool.map(left_out, cases, chunksize=1)
    print("| Device | ln measured/median | 68 % half width | quantile | ln density | ln marginal likelihood, least effective draws |")
    print("|---|---|---|---|---|---|")
    scores = []
    for name in names:
        mine = [r for r in results if r[0][0] == name]
        evidence = np.array([r[1] for r in mine])
        share = np.exp(evidence - evidence.max())
        weight = np.concatenate([s * r[3] for s, r in zip(share / share.sum(), mine)])
        mean, width = np.concatenate([r[4] for r in mine]), np.sqrt(np.concatenate([r[5] for r in mine]))
        out = kinds["DEVICE"] == name
        measured = (y + offset)[out].mean()

        def quantile(p):
            return brentq(lambda u: weight @ norm.cdf((u - mean) / width) - p, -30, 30)

        scores.append(np.log(weight @ norm.pdf(measured, mean, width)))
        print(f"| {name} | {measured - quantile(0.5):.3f} | {(quantile(0.8413447) - quantile(0.1586553)) / 2:.3f} | "
              f"{weight @ norm.cdf((measured - mean) / width):.3f} | {scores[-1]:.3f} | "
              + ", ".join(f"{e:.2f}" for e in evidence) + f"; {min(r[2] for r in mine):.0f} |")
    print(f"mean ln density {np.mean(scores):.3f}")
