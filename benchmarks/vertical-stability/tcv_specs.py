#!/usr/bin/env python3
"""Specifications for tools/figure_data of figure 5 of the TCV report. Usage: tcv_specs.py PDF OUT

The page is a scan turned by 90 degrees: the growth rate runs along the columns u (to the left) and
the abscissa along the rows v of the page at 200 dpi. Pixels are read at the centre of the crosses.
"""
import json
import pathlib
import sys

PANELS = {
    # name: abscissa, its references [v, value], growth rate references [u, value], points [v, u]
    "elongation": ([[245, 1.2], [1338, 1.8]], [[1569, 0], [2141, 1200]],
                   [[656, 1654], [1001, 1794], [1168, 1907], [1228, 2021], [1252, 2008]]),
    "triangularity": ([[245, -0.4], [1522, 0.6]], [[900, 0], [1471, 400]],
                      [[425, 1416], [557, 1394], [692, 1324], [802, 1265], [917, 1217],
                       [993, 1198], [1092, 1141], [1156, 1147], [1197, 1135]]),
    "height": ([[428, 0], [1335, 0.25]], [[229, 0], [800, 800]],
               [[428, 678], [697, 643], [1012, 667], [1301, 528], [1472, 480]]),
}

pdf, out = pathlib.Path(sys.argv[1]).resolve(), pathlib.Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
for name, (abscissa, rate, points) in PANELS.items():
    spec = {
        "source": {"pdf": str(pdf), "page": 15, "region": [0, 0, 819, 592], "dpi": 200},
        "citation": "Hofmann et al., LRP 562/96 (1996), Nucl. Fusion 37 (1997) 681, Fig. 5",
        "doi": "10.1088/0029-5515/37/5/i10",
        "plot_area": [min(r[0] for r in rate) - 5, min(r[0] for r in abscissa) - 5,
                      max(r[0] for r in rate) + 5, max(max(r[0] for r in abscissa),
                                                      max(p[0] for p in points)) + 60],
        "axes": {"x": {"scale": "linear", "refs": rate},
                 "y": {"scale": "linear", "refs": abscissa}},
        "curves": [{"name": name, "method": "manual", "sigma_px": 2,
                    "pixels": [[u, v] for v, u in points]}],
    }
    (out / f"{name}.json").write_text(json.dumps(spec, indent=1))
