"""Outboard 5/5 island at phi = 0 from edge traces: lines whose points near
the midplane (|Z| < 0.12 m) all lie in 6.215 < R < 6.26 m are trapped; the
O-point estimate is the centroid of the trapped line with the smallest R
extent, the radial width the largest R extent of a trapped line.

    python island_centre.py poincare.txt [cols: box|bs]
"""
import sys
import numpy as np
d = np.loadtxt(sys.argv[1]); c = (2, 3) if sys.argv[2] == "box" else (4, 5)
res = []
for line in np.unique(d[:, 0]):
    p = d[d[:, 0] == line][:, c]
    m = np.abs(p[:, 1]) < 0.12
    if m.sum() < 30: continue
    q = p[m]
    if q[:, 0].min() > 6.215 and q[:, 0].max() < 6.26:
        res.append((np.ptp(q[:, 0]), q[:, 0].mean(), np.ptp(q[:, 1]), int(line)))
res.sort()
if not res: print("no trapped line"); sys.exit()
print(f"trapped lines {len(res)}  O ~ R {res[0][1]:.4f} m  radial width {max(r[0] for r in res)*100:.2f} cm  vertical {max(r[2] for r in res)*100:.2f} cm")
