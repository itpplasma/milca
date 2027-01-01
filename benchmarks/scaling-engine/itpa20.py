"""Weighted least squares of Verdoolaege et al. 2021 (10.1088/1741-4326/abdb91) on the public set STD5.

Usage: itpa20.py STD5.csv [DB5.2.3.csv [SUMS]]. Weight of a row of device k with n_k rows: 1/(2 + sqrt(n_k)/4).
DB5.2.3.csv (https://osf.io/drwcq, CC-BY 4.0) adds the fit with the elongation V/(2 pi^2 a^2 R), its column KAREA, in place of the
elongation area/(pi a^2), the column KAPPAA of both files. SUMS: test/data/itpa20_sums.txt, the weighted sums of products for both fits.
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


def fit(x):
    z = np.column_stack([np.ones(len(y)), x])
    return np.linalg.solve(z.T @ (weight[:, None] * z), z.T @ (weight * y))


fits = [fit(x)]
if len(sys.argv) > 2:
    with open(sys.argv[2], newline="", encoding="latin-1") as file:
        full = list(csv.DictReader(file))
    partner = [full[int(r["IND"]) - 1] for r in rows]
    if any(p["TOK"].strip() != r["TOK"] for p, r in zip(partner, rows)):
        sys.exit("STD5 does not point into this table")
    volume = np.log([float(p["KAREA"]) for p in partner])
    fits.append(fit(np.column_stack([x[:, :6], volume, x[:, 7:]])))
    if len(sys.argv) > 3:
        z = np.column_stack([x, volume, y])
        z -= np.average(z, axis=0, weights=weight)
        with open(sys.argv[3], "w") as out:
            out.write("# Weighted sums of products of the centred logarithms of the public set STD5 (https://osf.io/drwcq, CC-BY 4.0),\n"
                      "# written by benchmarks/scaling-engine/itpa20.py. Rows and columns: " + ", ".join(INPUTS) + ",\n"
                      "# elongation V/(2 pi^2 a^2 R), TAUTH. KAPPAA is the elongation area/(pi a^2)\n")
            for line in z.T @ (weight[:, None] * z):
                out.write(" ".join(f"{v:.12e}" for v in line) + "\n")
print("factor " + ", ".join(f"{np.exp(f[0]):.4f}" for f in fits) + ", printed 0.053")
print("| Exponent | elongation from the area |" + " from the volume |" * (len(fits) - 1) + " printed | printed error |")
print("|---" * (len(fits) + 3) + "|")
for k, (name, p, e) in enumerate(zip(INPUTS, PRINTED, ERROR), 1):
    print(f"| {name} | " + " | ".join(f"{f[k]:.3f}" for f in fits) + f" | {p} | {e} |")
