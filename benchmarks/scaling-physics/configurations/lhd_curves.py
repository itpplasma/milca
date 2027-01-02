"""Fitted profiles of LHD read from Fig. 5 (a) to (c) of K. Tanaka et al., IAEA Fusion Energy Conference 2020.

Usage: lhd_curves.py PAPER.pdf PROFILES.csv. PAPER: https://conferences.iaea.org/event/214/contributions/17531/attachments/10249/14823/KTANAKA_FEC20220_proceeding_uploaded.pdf
Needs pdfimages (poppler), NumPy and Pillow. Each of the three colours is followed along the radius as the thickest smooth line, which
leaves out markers and error bars. Writes axis [m], rho, n_e [1e19 m^-3], T_e and T_i [keV], the input of lhd_profiles.py.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

COLOUR = {"3.60": (0, 125, 30), "3.75": (0, 0, 210), "3.90": (225, 0, 0)}
# Pixel of rho = 0 and value at the upper end of the axis, 288 pixels above and right of the origin, where rho = 1.2
PANEL = {"n": (103.5, 2.0), "te": (516.5, 5.0), "ti": (927.5, 1.2)}
BOTTOM, TOP, SIZE, STEP = 387, 101, 288, 4


def smooth(x, height, width):
    for axis, size in ((0, height), (1, width)):
        pad = [(size // 2, size // 2) if k == axis else (0, 0) for k in (0, 1)]
        total = np.cumsum(np.pad(x, pad, mode="edge"), axis)
        zero = np.zeros_like(np.take(total, [0], axis))
        total = np.concatenate([zero, total], axis)
        count = x.shape[axis]
        x = (np.take(total, np.arange(count) + size, axis) - np.take(total, np.arange(count), axis)) / size
    return x


def curve(image, colour, left, top):
    """Line of largest colour density whose height changes by at most STEP pixels from column to column."""
    near = np.exp(-((image - np.array(colour)) ** 2).sum(2) / (2 * 60**2))[TOP:BOTTOM - 1, int(left) + 4:int(left) + 241]
    score = smooth(near, 5, 9)
    rows, columns = score.shape
    cost, back = -score[:, 0], np.zeros((rows, columns), int)
    for j in range(1, columns):
        best = np.full(rows, np.inf)
        for d in range(-STEP, STEP + 1):
            moved = np.roll(cost, d) + 0.02 * abs(d) ** 1.5
            if d > 0:
                moved[:d] = np.inf
            elif d < 0:
                moved[d:] = np.inf
            better = moved < best
            best[better], back[better, j] = moved[better], d
        cost = best - score[:, j]
    at = np.zeros(columns, int)
    at[-1] = cost.argmin()
    for j in range(columns - 1, 0, -1):
        at[j - 1] = at[j] - back[at[j], j]
    centre = []
    for j, y in enumerate(at):
        k = np.arange(max(0, y - 3), min(rows, y + 4))
        centre.append(np.average(k, weights=near[k, j] + 1e-6))
    return (np.arange(columns) + int(left) + 4 - left) / SIZE * 1.2, (BOTTOM - TOP - np.array(centre)) / SIZE * top


with tempfile.TemporaryDirectory() as folder:
    subprocess.run(["pdfimages", "-png", "-f", "4", "-l", "4", sys.argv[1], f"{folder}/i"], check=True)
    image = np.asarray(Image.open(Path(folder) / "i-001.png").convert("RGB")).astype(float)
if image.shape[:2] != (809, 1218):
    sys.exit("another figure than expected")
with open(sys.argv[2], "w") as out:
    out.write("axis,rho,n,te,ti\n")
    for axis, colour in COLOUR.items():
        lines = [curve(image, colour, *PANEL[k]) for k in PANEL]
        for rho in np.arange(1, 20) / 20:
            out.write(f"{axis},{rho:.2f}," + ",".join(f"{np.interp(rho, *line):.3f}" for line in lines) + "\n")
