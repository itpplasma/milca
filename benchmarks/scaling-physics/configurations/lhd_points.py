"""The 119 points of LHD in figure 5 of Yamada et al. 2004, read from the vector graphics of the paper.

Usage: lhd_points.py PAPER.pdf [POINTS.csv]. Paper: https://www.osti.gov/etdeweb/servlets/purl/20633172. Needs PyMuPDF.
Prints the means that factor.py uses: effective ripple (geometric), ln(measured/ISS04) and its standard error.
"""
import csv
import sys

import numpy as np
import pymupdf

# Ends of the axes in the page: effective ripple 0 to 0.4, measured time over law 0 to 1.8. The legend covers the upper right corner
LEFT, RIGHT, BOTTOM, TOP = 328.44, 482.20, 704.34, 551.34
RED, LEGEND = (1, 0, 0), (359, 510, 587)
COUNT = {"3.60": 67, "3.75": 36, "3.90": 16}


def axis(path, rect):
    """Red markers: circle, square and triangle for the three positions of the axis."""
    if path == "cccc" and rect.width > 5.9:
        return "3.60"
    if path == "re" and rect.width > 6 and rect.height > 5:
        return "3.75"
    return "3.90" if path == "lll" and rect.width > 4.5 else None


points = {name: [] for name in COUNT}
for item in pymupdf.open(sys.argv[1])[4].get_drawings():
    rect = item["rect"]
    x, y = (rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2
    legend = LEGEND[0] < x < LEGEND[1] and y < LEGEND[2]
    if y < 504 or legend or item["type"] != "f" or tuple(round(c, 1) for c in item["fill"] or ()) != RED:
        continue
    name = axis("".join(i[0] for i in item["items"]), rect)
    if name:
        points[name].append((0.4 * (x - LEFT) / (RIGHT - LEFT), 1.8 * (BOTTOM - y) / (BOTTOM - TOP)))
for name, rows in points.items():
    if len(rows) != COUNT[name]:
        raise SystemExit(f"{name} m: {len(rows)} markers instead of {COUNT[name]}, not the file read before")
    ripple, level = np.log(rows).T
    print(f"{name} m  {len(rows)} points  ripple {np.exp(ripple.mean()):.3f}  ln(measured/ISS04) "
          f"{level.mean():.3f} +- {level.std(ddof=1) / len(rows)**0.5:.3f}")
if len(sys.argv) > 2:
    with open(sys.argv[2], "w", newline="") as file:
        table = csv.writer(file, lineterminator="\n")
        table.writerow(["axis", "effective_ripple", "measured_over_iss04"])
        table.writerows([name, f"{a:.4f}", f"{b:.4f}"] for name, rows in points.items() for a, b in rows)
