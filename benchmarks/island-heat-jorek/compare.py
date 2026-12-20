"""T/T(axis) through the O point (theta = 0) and the X point (theta = pi/2)
at phi = 0, MILCA (island_heat output) against JOREK (pol_line output).

usage: python3 compare.py OUT.png RATIO MILCA.txt JOREK_theta0.dat JOREK_theta90.dat [...]
       (groups of four after OUT.png)
"""
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


# JOREK keeps the background T_0 = 1e-6 of the imported pressure, which is
# also the Dirichlet edge value.
T_BG = 1.0e-6


def jorek(path):
    d = np.loadtxt(path, comments="#")
    u = np.hypot(d[:, 0] - 3.0, d[:, 1])
    return u, d[:, 2] - T_BG


out, args = sys.argv[1], sys.argv[2:]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
for i in range(0, len(args), 4):
    ratio, mf, j0, j90 = args[i:i + 4]
    m = np.loadtxt(mf)
    uo, to = jorek(j0)
    ux, tx = jorek(j90)
    for a, (col, uj, tj, lab) in zip(ax, [(1, uo, to, "O point, theta = 0"), (2, ux, tx, "X point, theta = pi/2")]):
        line, = a.plot(m[:, 0], m[:, col] / m[0, 1], label=f"MILCA {ratio}")
        a.plot(uj, tj / tj[0], "--", color=line.get_color(), label=f"JOREK {ratio}")
        a.set_title(lab)
        dev = np.max(np.abs(np.interp(m[:, 0], uj, tj / tj[0]) - m[:, col] / m[0, 1]))
        print(f"ratio {ratio} {lab}: max |dT/T(axis)| = {dev:.2e}")
for a in ax:
    a.set_xlabel("r/a at phi = 0")
    a.set_ylabel("T/T(axis)")
    a.legend(fontsize=7)
fig.tight_layout()
fig.savefig(out, dpi=120)
