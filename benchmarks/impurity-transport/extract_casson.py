"""Boron peaking of 29 phases of ASDEX Upgrade at r/a = 0.5 with the local plasma parameters, from
the vector graphics of Casson et al., Nucl. Fusion 53, 063026 (2013).

python -I extract_casson.py DIRECTORY > casson_2013.csv

DIRECTORY holds the figures of the source files of arXiv:1211.7312: scatter_exp_A_an2.eps and
scatter_exp_B_an2.eps (Fig. 3), compare_sims6.eps (Fig. 6) and q_profs_pap2.eps (Fig. 7).
- Every panel of Fig. 3 draws the 29 points at the same heights R/L_nB, which joins them.
- Fig. 6 adds the quasilinear result of GKW without rotodiffusion. Its rotation gradient and that of
  Table 1 are 1.04 = (10.8/10)^(1/2) times those of Fig. 3, the masses of boron in the normalisation.
- q and shear are those of the function parametrization in Fig. 7, linear in q95.
The resolution is better than 0.01 in all gradients.
"""

import re
import sys
from pathlib import Path

import numpy as np

directory = Path(sys.argv[1])
HEIGHT = (154, 3), (2512, -3)  # position and value of two ticks of R/L_nB
PANELS = {
    "scatter_exp_A_an2.eps": {
        "R/L_Te": (394, (502, 4), (1800, 10)),
        "R/L_Ti": (2283, (2571, 2), (3725, 6)),
        "Te/Ti": (4172, (4419, 0.8), (5903, 1.4)),
        "q95": (6061, (6061, 3), (7792, 8)),
    },
    "scatter_exp_B_an2.eps": {
        "R/L_n": (2283, (2324, 0), (3972, 4)),
        "Mach": (4172, (4172, 0), (5903, 0.8)),
        "u'": (6061, (6218, -1), (7792, 4)),
    },
}


def value(at, ticks):
    (p, a), (q, b) = ticks
    return a + (at - p) / (q - p) * (b - a)


def lines(name):
    text = (directory / name).read_text(errors="ignore")
    return text[text.index("%%EndPageSetup") :].splitlines()


def curve(numbers):
    """Points of a path given by its steps in reverse order and its start"""
    return np.cumsum(np.array(numbers).reshape(-1, 2)[::-1], 0)


def markers(rows, frame, shape=""):
    """Centres of the markers of one shape or all in a frame in the order drawn, each once"""
    found, inside = [], False
    for row in rows:
        if m := re.fullmatch(r"gs (\d+) (\d+) \d+ \d+ rc", row):
            inside = (int(m[1]), int(m[2])) == frame
        point = None
        if shape != "circle" and re.search(r" [45] MP$", row):
            p = curve([int(a) for a in row.split()[:-2]])
            if np.ptp(p, 0).max() < 200:
                point = tuple((p.min(0) + p.max(0)) / 2)
                if row.endswith(" 4 MP"):
                    # The diamonds of Fig. 6 place the points at 62 of the 95 units of a triangle
                    point = point[0], p[:, 1].max() - 62
        m = re.fullmatch(r"\s*(\d+)\s+\1\s+(\d+)\s+(\d+) FO", row)
        if shape != "polygon" and m:
            point = float(m[2]), float(m[3])
        if inside and point and point not in found:
            found.append(point)
    return found


table = {}
for name, panels in PANELS.items():
    rows = lines(name)
    for quantity, (left, *ticks) in panels.items():
        for x, y in markers(rows, (left, 154)):
            table.setdefault(y, {"R/L_nB": value(y, HEIGHT)})[quantity] = value(x, ticks)
assert len(table) == 29 and all(len(row) == 8 for row in table.values())

# Lower panel of Fig. 6: diamonds are the measurements again, circles the simulation, in one order
rows = [row for row in lines("compare_sims6.eps") if not re.match(r"gs (?!477 5116)", row)]
diamonds = [p for p in markers(rows, (477, 5116), "polygon") if p[1] > 5116]
circles = [p for p in markers(rows, (477, 5116), "circle") if p[1] > 5116]
for (x, y), (_, simulated) in zip(diamonds[:29], circles[:29], strict=True):
    row = min(table.values(), key=lambda r: abs(r["R/L_nB"] - value(y, ((5193, 3), (7512, -3)))))
    assert abs(1.037 * row["u'"] - value(x, ((945, 0), (2701, 3)))) < 0.03, (row, x, y)
    row["R/L_nB GKW"] = value(simulated, ((5193, 3), (7512, -3)))

# Blue curves of Fig. 7 for 600, 800 and 1000 kA, q95 of the discharges from Fig. 3
text, at = "\n".join(lines("q_profs_pap2.eps")), []
for top, *ticks in (
    (50, (1412, 1), (201, 9)),
    (1564, (2888, 1), (1753, 7)),
    (3078, (4340, 1), (3330, 5)),
):
    path = text[text.index(f"gs 272 {top} ") :]
    p = curve([int(a) for a in path[path.index("c8\n") + 3 : path.index(" MP stroke")].split()[:-1]])
    radius, q = value(p[:, 0], ((272, 0), (2243, 1))), value(p[:, 1], ticks)
    near = abs(radius - 0.5) < 0.05
    slope, middle = np.polyfit(radius[near] - 0.5, q[near], 1)
    at.append((np.interp(0.95, radius, q), middle, 0.5 * slope / middle))
at = np.array(sorted(at))
print("q95, q, shear at r/a = 0.5", at.round(3).tolist(), file=sys.stderr)
columns = ("R/L_n", "R/L_Ti", "R/L_Te", "Te/Ti", "q95", "q", "shear", "Mach", "u'", "R/L_nB")
print(",".join((*columns, "R/L_nB GKW")))
for row in table.values():
    row["q"], row["shear"] = (np.interp(row["q95"], at[:, 0], at[:, k]) for k in (1, 2))
    print(",".join(f"{row[c]:.3f}" for c in (*columns, "R/L_nB GKW")))
