"""Figure of the free-boundary benchmark (README.md): sections of the
spline-Fourier inverse map and VMEC++ on the Solov'ev and CTH-like decks, and the
boundary distance from the finest inverse-map run against wall time.
Usage: python fb_plot.py RUNROOT OUT.png"""
import pathlib, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "label-qa"))
from compare import curve_distance, plane_of, planes
root = pathlib.Path(sys.argv[1])
CASES = [("solovev_free_bdy", "Solov'ev deck, nfp 1", [0.0]),
         ("cth_iota", "CTH-like deck, nfp 5", [0.0, np.pi / 10, np.pi / 5])]
def surf(run, s):
    p = root / "runs" / run / "out" / f"surface_s{s}.txt"
    return planes(np.loadtxt(p)) if p.exists() else None
def wall(run):
    m = re.search(r"exit 0 wall (\d+) ms", (root / "runs" / run / "run.log").read_text())
    return int(m.group(1)) / 1000 if m else None
LADDER = {"sf-L": re.compile(r"^sf-L\d$"), "vmecpp-": re.compile(r"^vmecpp-\d+$")}
def ladder(case, prefix):
    runs = [p.name for p in (root / "runs" / case).iterdir() if LADDER[prefix].match(p.name)
            and (p / "out" / "surface_s1.00.txt").exists()]
    return sorted(runs, key=lambda n: int(re.sub(r"\D", "", n)))
def finest(case, prefix):
    runs = ladder(case, prefix)
    return runs[-1] if runs else None
fig, ax = plt.subplots(1, 3, figsize=(13, 4.3))
colors = ["#1f5fa8", "#c0392b", "#2e8b57"]
for i, (case, title, phis) in enumerate(CASES):
    a = ax[i]
    sf, vm = finest(case, "sf-L"), finest(case, "vmecpp-")
    for j, phi in enumerate(phis):
        for s in ("1.00", "0.50", "0.25"):
            for run, ls in ((sf, "-"), (vm, "--")):
                if run is None: continue
                t = surf(f"{case}/{run}", s)
                rows = plane_of(t, min(t, key=lambda p: abs(p - phi)))
                a.plot(np.append(rows[:, 2], rows[0, 2]), np.append(rows[:, 3], rows[0, 3]),
                       ls, color=colors[j], lw=1.2 if ls == "-" else 1.0)
    a.set_aspect("equal"); a.set_xlabel("R / m"); a.set_ylabel("Z / m")
    a.set_title(f"{title}\n— inverse map {sf}, -- VMEC++ {vm}", fontsize=9)
a = ax[2]
for case, title, _ in CASES:
    ref = finest(case, "sf-L")
    if len(ladder(case, "sf-L")) < 2: continue
    rb = surf(f"{case}/{ref}", "1.00")
    for prefix, marker in (("sf-L", "o-"), ("vmecpp-", "s--")):
        pts = []
        for name in ladder(case, prefix):
            if name == ref or wall(f"{case}/{name}") is None: continue
            b = surf(f"{case}/{name}", "1.00")
            d = max(curve_distance(plane_of(rb, q)[:, 2:5], rows[:, 2:5])[0].max() for q, rows in b.items())
            pts.append((wall(f"{case}/{name}"), d * 1e3))
        if pts:
            pts.sort(); x, y = zip(*pts)
            a.loglog(x, y, marker, label=f"{title.split(',')[0]}: {'inverse map' if prefix == 'sf-L' else 'VMEC++'}")
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xlabel("wall time / s (8 cores)"); a.set_ylabel("max boundary distance from finest inverse map / mm")
a.legend(fontsize=8); a.grid(True, which="both", alpha=0.3)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
