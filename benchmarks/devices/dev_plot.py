"""Heat map of the device campaign (README.md): max distance of the s = 0.5
surface from the finest GVEC-mode run (sf-REF), per deck and code; x: the run
failed (exit code), blank: not run or not converged. Rows in the order of the
CASE=LABEL arguments.
Usage: python dev_plot.py table.json OUT.png [CASE=LABEL ...]"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
t = json.load(open(sys.argv[1]))
labels = dict(a.split("=", 1) for a in sys.argv[3:])
codes = ["sf-L1", "sf-L2", "sf-L3", "sf-L4", "cemv-L2", "cemv-L4", "tri-24", "tri-fine",
         "vmecpp-101", "vmecpp-201"]
names = ["GVEC mode L1", "L2", "L3", "L4", "CEMV L2", "CEMV L4", "VMEC mode 24", "VMEC mode fine",
         "VMEC++ ns 101", "VMEC++ ns 201"]
cases = [c for c in labels if c in t] if labels else list(t)
d = np.full((len(cases), len(codes)), np.nan)
fail = []
for i, c in enumerate(cases):
    for j, k in enumerate(codes):
        r = t[c].get(k)
        if not r: continue
        if "d05_mm" in r: d[i, j] = max(r["d05_mm"], 1e-4)
        elif r.get("exit") not in (None, 0): fail.append((i, j))
fig, ax = plt.subplots(figsize=(11, 0.38*len(cases) + 1.8))
im = ax.imshow(d, norm=LogNorm(1e-4, 30), cmap="viridis_r", aspect="auto")
for i, j in fail: ax.text(j, i, "x", ha="center", va="center", color="#c0392b", fontsize=11)
for i in range(len(cases)):
    for j in range(len(codes)):
        if np.isfinite(d[i, j]): ax.text(j, i, f"{d[i, j]:.2g}", ha="center", va="center", fontsize=6.5,
                                         color="white" if d[i, j] < 0.03 else "black")
ax.set_xticks(range(len(codes)), names, rotation=35, ha="right", fontsize=8)
ax.set_yticks(range(len(cases)), [labels.get(c, c) for c in cases], fontsize=8)
fig.colorbar(im, ax=ax, label="max distance of s = 0.5 from GVEC mode REF / mm")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
