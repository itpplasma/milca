"""Poincare sections at phi = 0 of the W7-X coil box.

    python plot_poincare.py OUT.png DECK vac_poincare.txt[:label] [eq_poincare.txt:label ...]

poincare.txt rows: line period R_box Z_box R_BS Z_BS (m). The first panel is
direct Biot-Savart from the vacuum file, then the box field of every file;
the last row zooms on the outboard 5/5 island. DECK: VMEC input whose
boundary (phi = 0) is drawn for orientation.
"""
import re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out, deck = sys.argv[1], sys.argv[2]
files = [a.split(":") for a in sys.argv[3:]]
txt = open(deck).read()
th = np.linspace(0, 2 * np.pi, 400)
Rb = sum(float(v) * np.cos(int(m) * th) for n, m, v in re.findall(r"RBC\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+0-9.eE]+)", txt, re.I))
Zb = sum(float(v) * np.sin(int(m) * th) for n, m, v in re.findall(r"ZBS\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+0-9.eE]+)", txt, re.I))
data = [(np.loadtxt(f), lab) for f, lab in files]
panels = [("direct Biot-Savart (coils)", data[0][0][:, 4], data[0][0][:, 5], data[0][0][:, 0])]
for d, lab in data:
    panels.append((lab, d[:, 2], d[:, 3], d[:, 0]))
n = len(panels)
fig, axes = plt.subplots(2, n, figsize=(4.0 * n, 9.6), gridspec_kw=dict(height_ratios=[1.35, 1]))
for j, (lab, R, Z, line) in enumerate(panels):
    for k, (lo, hi, box) in enumerate([(4.8, 6.4, None), (6.05, 6.32, (-0.14, 0.14))]):
        a = axes[k, j]
        a.scatter(R, Z, s=0.4, c=line, cmap="viridis", linewidths=0, rasterized=True)
        a.plot(Rb, Zb, color="C3", lw=0.8, label="VMEC boundary" if (j == 0 and k == 0) else None)
        a.set_xlim(lo, hi)
        if box: a.set_ylim(*box)
        else: a.set_ylim(-1.0, 1.0)
        a.set_aspect("equal"); a.set_xlabel("R / m"); a.set_ylabel("Z / m")
        a.set_title(lab if k == 0 else "zoom: outboard 5/5 island", fontsize=10)
axes[0, 0].legend(fontsize=8, loc="lower left")
fig.tight_layout(); fig.savefig(out, dpi=140); print("wrote", out)
