"""Marker centres and error bars of Fig. 8 in Henderson et al. (2021), read from its vector
drawing. Usage: extract_figure8.py PAPER.pdf > henderson_2021_figure8.csv
"""

import sys

import pdfplumber

PANELS = {(1.0, 0.0, 0.0): "AUG", (0.0, 0.0, 1.0): "JET"}


def main():
    page = pdfplumber.open(sys.argv[1]).pages[6]
    # Minor ticks at every per cent (0 to 25) below both panels and beside each one
    ticks = sorted({round(line["x0"], 2) for line in page.lines
                    if abs(line["x0"] - line["x1"]) < 0.01 and 228 < line["top"] < 229
                    and 70 < line["x0"] < 280})
    assert len(ticks) == 26
    left, step = ticks[0], (ticks[-1] - ticks[0]) / 25
    rows = []
    for panel in PANELS.values():
        low, high = (50, 210) if panel == "AUG" else (225, 380)
        side = sorted({round(line["top"], 2) for line in page.lines
                       if abs(line["top"] - line["bottom"]) < 0.01 and low < line["top"] < high
                       and abs(line["x0"] - left) < 0.1 and line["x1"] - line["x0"] < 6})
        assert len(side) == 26, len(side)
        up = (side[-1] - side[0]) / 25
        for c in page.curves:
            colour = tuple(c["non_stroking_color"] or ())
            if not c["fill"] or PANELS.get(colour) != panel or not 4.5 < c["width"] < 5:
                continue
            x, y = (c["x0"] + c["x1"]) / 2, (c["top"] + c["bottom"]) / 2
            across = [q for q in page.lines if abs(q["top"] - y) < 0.05 and q["top"] == q["bottom"]
                      and q["x0"] < x < q["x1"]]
            along = [q for q in page.lines if abs(q["x0"] - x) < 0.05 and q["x0"] == q["x1"]
                     and q["top"] < y < q["bottom"]]
            wide = max(across, key=lambda q: q["x1"] - q["x0"])
            tall = max(along, key=lambda q: q["bottom"] - q["top"])
            rows.append((panel, (x - left) / step, (side[-1] - y) / up,
                         (wide["x1"] - wide["x0"]) / 2 / step,
                         (side[-1] - tall["bottom"]) / up, (side[-1] - tall["top"]) / up))
    print("# Henderson et al., Nucl. Mater. Energy 28 (2021) 101000, Fig. 8, CC BY-NC-ND 4.0")
    print("# doi 10.1016/j.nme.2021.101000. Nitrogen over electron density in %, read to 0.01")
    print("device,regression,measured,regression_error,measured_low,measured_high")
    for row in sorted(set(rows)):
        print(row[0] + "," + ",".join(f"{value:.2f}" for value in row[1:]))


if __name__ == "__main__":
    main()
