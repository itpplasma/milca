"""Time to slow down in TFTR 66887 over the curves of Fig. 7(a) of Budny 1994: slowing.py TFTR_CSV SLOWING_CSV

(1) of docs/beam-fusion.md written again, until 3/2 T_i, once with the Coulomb logarithm of the ions from their
speed and once with that of the electrons for both. Beam ions of 105 keV, alpha particles of 3.52 MeV."""
import csv
import sys

import numpy as np

D, T, U = 2.01355, 3.01550, 1.66053907e-27
Q, ME, EPS, HBAR = 1.602176634e-19, 9.1093837e-31, 8.8541878e-12, 1.054571817e-34
KEV = 1e3 * Q
rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["case"] == "DT"]
table = {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "case"}


def speed(e, m):
    return np.sqrt(2 * e * KEV / (m * U))


def time(x, m, e, z, same):
    ne, nd, nt, nb, carbon, te, ti = (np.interp(x, table["x"], table[c])
                                      for c in ("ne", "nD", "nT", "nbeam", "nimp", "Te", "Ti"))
    n = ne * 1e19
    # Births of D and T share the fast ions in the parts 0.53 and 0.47
    friction = ((nd + 0.53 * nb) / D + (nt + 0.47 * nb) / T + 3 * carbon) / ne
    electrons = 24 - np.log(np.sqrt(n / 1e6) / (te * 1e3))
    mu, v = m * 2.4 / (m + 2.4) * U, speed(e, m)
    ions = electrons if same else np.log(np.sqrt(EPS * te * 1e3 / (n * Q)) / max(
        z * Q ** 2 / (4 * np.pi * EPS * mu * v ** 2), HBAR / (2 * mu * v)))
    tau = 3 * (2 * np.pi) ** 1.5 * EPS ** 2 * m * U * (te * KEV) ** 1.5 / (np.sqrt(ME) * n * Q ** 4 * electrons) / z ** 2
    critical = te * m * U / ME * (0.75 * np.sqrt(np.pi) * ME / U * friction * ions / electrons) ** (2 / 3)
    return tau / 3 * np.log((e ** 1.5 + critical ** 1.5) / ((1.5 * ti) ** 1.5 + critical ** 1.5))


print("logarithms,x,D,T,alpha,D/T,D/T in the figure")
for same in (False, True):
    for r in csv.DictReader(open(sys.argv[2])):
        x, read = float(r["x"]), [float(r[k]) for k in ("D", "T", "alpha")]
        mine = [time(x, D, 105, 1, same), time(x, T, 105, 1, same), time(x, 4.0015, 3520, 2, same)]
        print(f"{'equal' if same else 'own'},{x:g}," + ",".join(f"{a / b:.2f}" for a, b in zip(mine, read))
              + f",{mine[0] / mine[1]:.2f},{read[0] / read[1]:.2f}")
