"""Measured penetration depths of hydrogen pellets in W7-X and LHD against the closed form
for linear profiles, eq. (5) of docs/pellet-fuelling.md.

The figures plot the measured depth against the law 0.079 T^(-5/9) n^(-1/9) N^(5/27) v^(1/3) of
the same discharges, so that the abscissa carries the inputs. The markers are read from the vector
graphics of the papers, which the reader downloads:
  W7X.pdf  Damm et al., Nucl. Fusion 66 (2026) 026031, doi 10.1088/1741-4326/ae2a4f, fig. 2(a)
  LHD.pdf  Hoshino et al., Plasma Fusion Res. 1 (2006) 033, doi 10.1585/pfr.1.033, fig. 5
Usage: uv run --no-project --with pymupdf,numpy python -I penetration.py W7X.pdf LHD.pdf
"""
import sys

import numpy as np
import pymupdf

DALTON, DEUTERIUM = 1.66053907e-27, 2.014


def prefactor(mass, solid, minor):
    """(5) at 1 keV, 1e20 m^-3, 1e20 atoms and 1 m/s."""
    c = 39e-3 / (DEUTERIUM * DALTON) / (2 ** (5 / 3) * 2e-3 ** (4 / 3)) * (mass / DEUTERIUM) ** (-1 / 3)
    r = (3e20 / (4 * np.pi * solid)) ** (1 / 3)
    return (9 / 5 * 4 * np.pi * solid * r ** (5 / 3) / (c * minor)) ** (1 / 3)


def w7x(path):
    """Measured depth and law, stars (outside) then crosses (inside)."""
    frame = pymupdf.Rect(213.529, 126.748, 351.289, 229.743)
    found = {10: [], 2: []}
    for d in pymupdf.open(path)[5].get_drawings():
        r = d["rect"]
        if d["type"] != "f" or len(d["items"]) not in found or not frame.contains(r):
            continue
        if not 3.5 < r.width < 4.2 or max(d["fill"]) < 0.1:  # the legend is black
            continue
        # The centre of a five-pointed star lies above the middle of its box
        y = r.y0 + r.height / (1 + np.cos(np.pi / 5)) if len(d["items"]) == 10 else (r.y0 + r.y1) / 2
        found[len(d["items"])].append([((r.x0 + r.x1) / 2 - frame.x0) / frame.width,
                                       (frame.y1 - y) / frame.height])
    return [np.array(found[k]) for k in (10, 2)]


def lhd(path):
    """Measured depth and law for a low and a high energy of the fast ions (blue, red)."""
    page = pymupdf.open(path)[4].get_drawings()
    x0, x1, y0, y1 = 367.90, 526.16, 74.17, 232.43  # frame
    found = {"low": [], "high": []}
    white = None
    for d in page:
        r = d["rect"]
        if d["type"] == "f" and min(d["fill"]) > 0.99 and len(d["items"]) in (3, 4):
            white = r  # the inside of the next marker
            continue
        if white is None or not white.intersects(r):
            continue
        colour = d["fill"] or d["color"]
        name = {(0, 0): "low", (1, 0): "high"}.get((round(colour[0]), round(colour[1])))
        if name and white.x0 > x0 and white.y1 < y1 and not (white.x0 < 385 and white.y1 < 122):
            centre = white.y1 - white.height / (3 if len(d["items"]) == 15 else 2)
            found[name].append([(y1 - centre) / (y1 - y0), ((white.x0 + white.x1) / 2 - x0) / (x1 - x0)])
        white = None
    return [np.array(found[k]) for k in ("low", "high")]


def report(name, data, factor):
    ratio = data[:, 1] * factor / data[:, 0]
    low, middle, high = np.percentile(ratio, [16, 50, 84])
    print(f"{name:34s} {len(data):5d} {data[:, 0].min():5.2f}-{data[:, 0].max():4.2f} "
          f"{middle:7.2f} {low:6.2f}-{high:4.2f}")
    return ratio


def main():
    # Hydrogen, minor radii 0.5 m (W7-X) and 0.6 m (LHD)
    factors = [prefactor(1.008, 5.30e28, a) / 0.079 for a in (0.5, 0.6)]
    print("(5) over the published law: W7-X %.3f, LHD %.3f" % tuple(factors))
    print(f"{'':34s} {'shots':>5s} {'depth/a':>10s} {'median':>7s} {'16-84 %':>11s}   model over measurement")
    outside, inside = w7x(sys.argv[1])
    low, high = lhd(sys.argv[2])
    every = [report("W7-X, from the outside", outside, factors[0]),
             report("W7-X, from the inside", inside, factors[0]),
             report("LHD, few fast ions", low, factors[1])]
    report("LHD, more than 5 % fast ions", high, factors[1])
    # Lorenz et al., IAEA fusion energy conference, post-deadline paper 5: 0.165 and 0.212 m at 240 and
    # 560 m/s, 0.09 and 0.12 m from the regression of the pellet database.
    print("ASDEX Upgrade, from the inside, database regression over measurement: %.2f %.2f"
          % (9 / 16.5, 12 / 21.2))
    # Equal weight of the three groups without fast ions
    pooled = np.sort(np.concatenate([np.quantile(r, np.linspace(0.005, 0.995, 100)) for r in every]))
    print("factor that holds two of three shots of the first three groups: %.2f"
          % np.exp(np.quantile(abs(np.log(pooled)), 2 / 3)))


main()
