"""Device campaign table: max distance (mm) of the s = 0.5 surface of every
run from sf-REF (the finest spline-Fourier inverse-map run), energy deviation, wall time.
DESC references (raw/desc-ref/<case>/wout.nc of the first run root, written
by prep_desc.py) are exported on the fly.
Usage: python dev_compare.py RUNROOT [RUNROOT ...] > table.json"""
import json, pathlib, re, sys
import numpy as np
here = pathlib.Path(sys.argv[1])
bench = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(bench / "label-qa"))
sys.path.insert(0, str(bench / "flux-map-vs-vmec"))
from compare import curve_distance, plane_of, planes
from export_wout import export_wout
CODES = ["sf-L1", "sf-L2", "sf-L3", "sf-L4", "sf-REF", "direct-L2", "direct-L4", "tri-24", "tri-fine", "vmecpp-101", "vmecpp-201", "desc"]
def surf(d):
    p = d / "surface_s0.50.txt"
    return planes(np.loadtxt(p)) if p.exists() else None
def dist(a, b):
    return max(curve_distance(plane_of(b, p)[:, 2:5], rows[:, 2:5])[0].max() for p, rows in a.items())
def info(run):
    out = {"exit": None}
    log = run / "run.log"
    if log.exists():
        m = re.search(r"exit (\d+) wall (\d+) ms", log.read_text())
        if m: out.update(exit=int(m.group(1)), wall=int(m.group(2)) / 1000)
    s = run / "out" / "summary.json"
    if s.exists():
        j = json.loads(s.read_text()); out["energy"] = j.get("energy_T2m3")
    return out
# runs per case and code; a later run root replaces a code's run
runs = {}
for root in map(pathlib.Path, sys.argv[1:]):
    for case in sorted((root / "runs").iterdir()):
        for run in case.iterdir():
            if run.name in CODES and run.name != "desc":
                runs.setdefault(case.name, {})[run.name] = run
table = {}
for name, codes in sorted(runs.items()):
    row = {}
    ref = surf(codes["sf-REF"] / "out") if "sf-REF" in codes else None
    eref = info(codes["sf-REF"]).get("energy") if "sf-REF" in codes else None
    dref = here / "raw" / "desc-ref" / name
    if (dref / "wout.nc").exists():
        try:
            export_wout(dref / "wout.nc", dref / "out")
            dsurf = surf(dref / "out")
            row["desc"] = {"d05_mm": dist(dsurf, ref) * 1e3} if ref is not None else {}
        except Exception as ex:
            row["desc"] = {"error": str(ex)[:80]}
    for code, run in codes.items():
        r = info(run); s5 = surf(run / "out")
        if s5 is not None and ref is not None:
            r["d05_mm"] = dist(s5, ref) * 1e3
        if r.get("energy") and eref:
            r["dW"] = r["energy"] / eref - 1
        row[code] = r
    table[name] = row
json.dump(table, sys.stdout, indent=1)
