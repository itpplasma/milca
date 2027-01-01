"""Points of figure 9 of arXiv:2509.26357, reflection of an O mode beam from a cold slab.

pdfimages -png 2509.26357.pdf im; python -I ox_slab_points.py im-002.png > published/ox-slab/points.csv

A marker is found at the k0 L of the calculations as the rows with at least 4 of 7 pixels in the
colour of its code. One pixel is 0.0015 in the reflection, hidden markers are left out.
"""
import sys

import numpy as np
from PIL import Image

COLOURS = {"IPF-FDMC": (0, 128, 0), "EMIT-2D": (0, 191, 191), "ERMES": (255, 0, 0), "FFW": (0, 0, 255),
           "CUWA-2D": (0, 0, 0), "CUWA-3D": (191, 191, 0)}
LENGTHS = [2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25]

image = np.array(Image.open(sys.argv[1]).convert("RGB")).astype(int)
grid = abs(image - 191).max(2) < 12
rows = [i for i in range(image.shape[0]) if grid[i].sum() > 150]  # 0.35 to 0.05 in steps of 0.05
cols = [j for j in range(image.shape[1]) if grid[:, j].sum() > 90]  # k0 L = 5 to 25 in steps of 5
assert len(rows) == 7 and len(cols) == 5
print("# Otin et al., arXiv:2509.26357, figure 9. 28 GHz, 0.85 T, waist 4 wave lengths, linear density")
print("code,k0L,reflection")
for code, colour in COLOURS.items():
    mask = abs(image - np.array(colour)).max(2) < 60
    mask[:112, 172:262] = False  # legend
    for length in LENGTHS:
        j = round(cols[0] + (length - 5) * (cols[-1] - cols[0]) / 20)
        hit = np.where(mask[7:222, j - 3 : j + 4].sum(1) >= (2 if code == "FFW" else 4))[0] + 7
        if len(hit) >= 3:
            print(f"{code},{length},{0.05 + (rows[-1] - hit.mean()) * 0.3 / (rows[-1] - rows[0]):.3f}")
