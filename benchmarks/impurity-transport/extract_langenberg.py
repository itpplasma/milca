"""Curves of Langenberg et al., Phys. Plasmas 27, 052510 (2020), Figs. 1 and 4, vector graphics.

python -I extract_langenberg.py PAPER.pdf > langenberg_2020.csv

PAPER.pdf is the author version of 22 April 2020. Needs pdftocairo (poppler). The axes follow from
the first and last tick of every panel, so that only the width of a line, 0.5 % of an axis, is
uncertain. Rows: curve, rho, value.
"""

import re
import subprocess
import sys
import tempfile

import numpy as np

# Page, colour in percent, dashed, (x of rho 0 and 1), (y, value) at two ticks, index of equals
RED, BLUE, ORANGE = ("100%", "0%", "0%"), ("0%", "0%", "100%"), ("100%", "63", "0%")
SILICON, TUNGSTEN = ("100%", "63", "0%"), ("0%", "0%", "49")
A, C, B = (46.940, 381.745), (46.940, 381.745), (47.339, 382.13)
LEFT, RIGHT = (64.646, 324.690), (416.816, 676.857)
D, V = ((-184.395, 0.0), (-31.529, 0.006)), ((-160.612, 0.0), (-28.75, 0.5))
CURVES = {
    "electron_temperature_keV": (2, RED, False, A, ((340.44, 0.0), (475.54, 7.0)), 0),
    "ion_temperature_keV": (2, BLUE, False, A, ((340.44, 0.0), (475.54, 7.0)), 0),
    "density_1e19": (2, RED, False, C, ((16.18, 0.0), (151.29, 4.0)), 1),
    "electric_field_kV_m": (2, ORANGE, False, B, ((195.70, -40.0), (293.96, 40.0)), 0),
    "D_silicon_sfincs": (4, SILICON, True, LEFT, D, 0),
    "D_silicon_dkes": (4, SILICON, False, LEFT, D, 0),
    "D_tungsten_sfincs": (4, TUNGSTEN, True, LEFT, D, 0),
    "D_tungsten_dkes": (4, TUNGSTEN, False, LEFT, D, 0),
    "v_silicon_sfincs": (4, SILICON, True, RIGHT, V, 0),
    "v_silicon_dkes": (4, SILICON, False, RIGHT, V, 0),
    "v_tungsten_sfincs": (4, TUNGSTEN, True, RIGHT, V, 0),
    "v_tungsten_dkes": (4, TUNGSTEN, False, RIGHT, V, 0),
}


def paths(pdf, page):
    """Colour, dashed and points of the lines of more than 12 segments in one panel"""
    with tempfile.NamedTemporaryFile(suffix=".svg") as f:
        subprocess.run(
            ["pdftocairo", "-svg", "-f", str(page), "-l", str(page), pdf, f.name], check=True
        )
        text = open(f.name).read()
    for a in re.findall(r"<path ([^>]*?)/>", text):
        d, colour = re.search(r' ?d="([^"]*)"', a)[1], re.search(r'stroke="rgb\(([^)]*)\)"', a)
        if colour and d.count("L") > 12:
            yield (
                colour[1].split(", "),
                "stroke-dasharray" in a,
                np.array(re.findall(r"-?[\d.]+", d), float).reshape(-1, 2),
            )


pages = {p: list(paths(sys.argv[1], p)) for p in (2, 4)}
print("curve,rho,value")
for name, (page, colour, dashed, (x0, x1), ((y0, v0), (y1, v1)), position) in CURVES.items():
    low, high = sorted((y0, y1))
    found = [
        p
        for c, dash, p in pages[page]
        if dash == dashed
        and all(map(str.startswith, c, colour))
        and x0 - 1 < p[0, 0] < x0 + 40
        and p[-1, 0] < x1 + 1
        and low - 30 < p[:, 1].min()
        and p[:, 1].max() < high + 30
    ]
    points = found[0]
    rho, value = (points[:, 0] - x0) / (x1 - x0), v0 + (points[:, 1] - y0) / (y1 - y0) * (v1 - v0)
    for at in np.arange(0.05, 0.96, 0.05):
        if rho[0] <= at <= rho[-1]:
            print(f"{name},{at:.2f},{np.interp(at, rho, value):.4g}")
