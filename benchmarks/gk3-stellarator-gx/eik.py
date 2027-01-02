"""Tube of tubes.py as geometry file and input of GX.

usage: python3 -I eik.py TUBE.csv NHERMITE NLAGUERRE TEMPLATE.in      TEMPLATE: ../gk2-cbc-gx/cyclone_gx.in

Writes TUBE.eik.out and gTUBE_NHERMITE_NLAGUERRE.in. The line length comes from TUBE.nml.
"""
import math
import pathlib
import re
import sys

source, nm, nl, template = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3], pathlib.Path(sys.argv[4]).read_text()
rows = [[float(x) for x in row.split(",")] for row in source.read_text().splitlines() if row[0] != "#"]
(tprim, fprim, _), line = rows[0], rows[1:]
n = len(line)
length = float(re.search(r"line_length=([0-9.eE+-]+)", source.with_suffix(".nml").read_text()).group(1))
line.append(line[0])
# B, |grad x|^2, |grad y|^2, grad x . grad y, curvature and grad-B drift in y, then in x. GX takes twice the drifts.
blocks = [
    ("gbdrift gradpar grho tgrid", lambda r: (2 * r[5], 2 * math.pi / length, math.sqrt(r[1]))),
    ("cvdrift gds2 bmag tgrid", lambda r: (2 * r[4], r[2], r[0])),
    ("gds21 gds22 tgrid", lambda r: (r[3], r[1])),
    ("cvdrift0 gbdrift0 tgrid", lambda r: (2 * r[6], 2 * r[7])),
]
with open(f"{source.stem}.eik.out", "w") as f:
    print("ntgrid nperiod ntheta drhodpsi rmaj shat kxfac q", file=f)
    print(n // 2, 1, n, 1.0, 1.0, 1.0, 1.0, 1.0, file=f)
    for head, values in blocks:
        print(head, file=f)
        for k, r in enumerate(line):
            print(*(f"{v:.9e}" for v in (*values(r), 2 * math.pi * k / n - math.pi)), file=f)
text = template
for key, value in {
    "ntheta": n, "ny": 64, "nx": 64, "nhermite": nm, "nlaguerre": nl, "y0": "10.0\n x0 = 10.0", "boundary": '"periodic"',
    "geo_file": f'"{source.stem}.eik.out"', "t_max": 800.0, "nwrite": 50, "tprim": f"[ {tprim}, 0.0 ]",
    "fprim": f"[ {fprim}, 0.0 ]", "vnewk": "[ 0.01, 0.0 ]",
}.items():
    text, count = re.subn(rf"(?m)^( *{key} *=).*$", lambda m: f"{m[1]} {value}", text)
    if count != 1:
        raise SystemExit(f"{key}: {count} places in the template")
pathlib.Path(f"g{source.stem}_{nm}_{nl}.in").write_text(text)
