"""Free-boundary comparison: max distance (mm) of the boundary (s = 1) and
of s = 0.5, and the axis, of every run of a case from a reference run.
Usage: python fb_compare.py CASEDIR REF"""
import json, pathlib, re, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "label-qa"))
from compare import curve_distance, plane_of, planes
case = pathlib.Path(sys.argv[1]); ref = sys.argv[2]
def load(d, s):
    p = d / "out" / f"surface_s{s}.txt"
    return planes(np.loadtxt(p)) if p.exists() else None
def dist(a, b):
    return max(curve_distance(plane_of(b, p)[:, 2:5], rows[:, 2:5])[0].max() for p, rows in a.items())
def axis(d):
    p = d / "out" / "axis.txt"
    return np.loadtxt(p) if p.exists() else None
R = case / ref
rb, r5, ra = load(R, "1.00"), load(R, "0.50"), axis(R)
print(f"{'run':12s} {'bnd mm':>9s} {'s0.5 mm':>9s} {'axis mm':>9s} {'wall s':>8s}")
for d in sorted(case.iterdir()):
    b, h, a = load(d, "1.00"), load(d, "0.50"), axis(d)
    wall = ""
    log = d / "run.log"
    if log.exists():
        m = re.search(r"exit (\d+) wall (\d+) ms", log.read_text())
        if m: wall = f"{int(m.group(2))/1000:8.1f}" + ("" if m.group(1) == "0" else f" exit {m.group(1)}")
    if b is None:
        print(f"{d.name:12s} {'-':>9s} {'-':>9s} {'-':>9s} {wall}"); continue
    da = np.max(np.hypot(a[:, 1] - ra[:, 1], a[:, 2] - ra[:, 2])) * 1e3
    print(f"{d.name:12s} {dist(b, rb)*1e3:9.3f} {dist(h, r5)*1e3:9.3f} {da:9.3f} {wall}")
