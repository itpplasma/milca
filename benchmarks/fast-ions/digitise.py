"""Published figures to numbers, from their vector graphics.

usage: uv run --with pymupdf python digitise.py gene PDF > gene.csv
       uv run --with pymupdf python digitise.py gs2 PDF > alphas.csv

gene: figures 1, 4 and 5 of A. Di Siena et al., Nucl. Fusion 58, 054002 (2018), doi:10.1088/1741-4326/aaaf26.
gs2: figure 1 of G. J. Wilkie et al., J. Plasma Phys. 81, 905810306 (2015), arXiv:1408.4967.

The vertices of the coloured curves are the runs. The grid lines give the scales, so that the reading error is the
rounding of the file, 0.01 pt: 3e-5 c_s/a in figure 1. Horizontal dashed lines are the values without fast ions
(reference) and with the ions that the fast ones leave (dilution).
"""
import sys

import pymupdf

BLUE, RED, GOLD, GREEN, BLACK = (0, 0, 1), (1, 0, 0), (1, .84, 0), (0, .5, 0), (0, 0, 0)
# page, panel, frame, x and y of two grid lines and their values, names of the curves by colour
PANELS = {"gene": [
    (1, "1a", (339, 62, 433, 128), (357.1, 10, 408.8, 30), (127.6, 0.2, 73.6, 0.35),
     {BLUE: "helium"}, {RED: "reference", BLACK: "dilution"}),
    (1, "1b", (462, 62, 556, 128), (480.5, 10, 532.4, 30), (127.5, 0.3, 76.1, 0.34),
     {BLUE: "deuterium"}, {RED: "reference", BLACK: "dilution"}),
    (3, "4a", (71, 62, 172, 127), (79.5, 20, 156.4, 120), (126.2, 0.0, 75.6, 0.4),
     {BLUE: "T5.5", RED: "T6", GOLD: "T12", GREEN: "T26"}, {BLACK: "dilution"}),
    (3, "4b", (195, 62, 297, 127), (215.7, 10, 271.2, 30), (126.1, 0.15, 71.0, 0.35),
     {BLUE: "electrostatic", RED: "magnetic"}, {}),
    (3, "5", (374, 62, 512, 159), (394.4, 10, 495.0, 35), (158.5, 0.5, 67.3, 1.0),
     {BLUE: "nonlinear electrostatic", RED: "growth rate electrostatic ky=0.2"}, {}),
], "gs2": [
    (7, "1", (232, 127, 384, 241), (259.7, 0.05, 372.2, 0.25), (240.6, 0.0, 127.1, 0.2),
     {RED: "slowing", BLUE: "dilution", GREEN: "maxwellian"}, {}),
]}


def near(color, wanted):
    return color and all(abs(a - b) < 0.02 for a, b in zip(color, wanted))


def main():
    doc = pymupdf.open(sys.argv[2])
    print("figure,curve,x,y")
    for page, panel, frame, x, y, curves, levels in PANELS[sys.argv[1]]:
        def value(p):
            return (x[1] + (p[0] - x[0]) * (x[3] - x[1]) / (x[2] - x[0]),
                    y[1] + (p[1] - y[0]) * (y[3] - y[1]) / (y[2] - y[0]))

        seen = set()
        for g in doc[page].get_drawings():
            r = g["rect"]
            if not (frame[0] <= r.x0 and r.x1 <= frame[2] and frame[1] <= r.y0 and r.y1 <= frame[3]):
                continue
            lines = [i for i in g["items"] if i[0] == "l"]
            if not lines:
                continue
            chain = [lines[0][1]] + [i[2] for i in lines]
            joined = all(abs(a[2].x - b[1].x) + abs(a[2].y - b[1].y) < 1e-3 for a, b in zip(lines, lines[1:]))
            for color, name in curves.items():
                if near(g.get("color"), color) and joined and len(lines) >= 4 and r.width > 25 and name not in seen:
                    if all(b.x > a.x for a, b in zip(chain, chain[1:])):
                        seen.add(name)
                        for p in chain:
                            print("{},{},{:.2f},{:.4f}".format(panel, name, *value(p)))
            for color, name in levels.items():
                if near(g.get("color"), color) and len(lines) == 1 and r.width > 80 and "1.302" in g["dashes"]:
                    print(f"{panel},{name},,{value(chain[0])[1]:.4f}")


if __name__ == "__main__":
    main()
