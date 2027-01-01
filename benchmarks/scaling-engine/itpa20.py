"""Weighted least squares of Verdoolaege et al. 2021 (10.1088/1741-4326/abdb91) on the public set STD5.

Usage: itpa20.py STD5.csv. Weight of a row of device k with n_k rows: 1/(2 + sqrt(n_k)/4).
"""
import csv
import sys

import numpy as np

INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
PRINTED = [0.98, 0.22, 0.24, -0.669, 1.71, 0.36, 0.80, 0.35, 0.20]
ERROR = [0.19, 0.18, 0.11, 0.059, 0.32, 0.39, 0.38, 0.66, 0.17]
with open(sys.argv[1], newline="") as file:
    rows = list(csv.DictReader(file))
x = np.log(np.abs([[float(r[c]) for c in INPUTS] for r in rows]))
y = np.log([float(r["TAUTH"]) for r in rows])
names = np.array([r["TOK"] for r in rows])
count = {k: (names == k).sum() for k in set(names)}
weight = np.array([1 / (2 + np.sqrt(count[k]) / 4) for k in names])
z = np.column_stack([np.ones(len(y)), x])
fit = np.linalg.solve(z.T @ (weight[:, None] * z), z.T @ (weight * y))
print(f"factor {np.exp(fit[0]):.4f}, printed 0.053\n| Exponent | here | printed | printed error |\n|---|---|---|---|")
for name, b, p, e in zip(INPUTS, fit[1:], PRINTED, ERROR):
    print(f"| {name} | {b:.3f} | {p} | {e} |")
