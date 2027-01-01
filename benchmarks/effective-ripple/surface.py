"""surface.py FILE.bc S : writes the surface of a Boozer file nearest to S to surface.txt for read_booz_in.f90.

The phase of the file is m theta - n N_p zeta and its v is (zeta - phi) N_p/(2 pi), as |dr/dl| = 1 shows. Lines with a
negative iota are mirrored in theta, because NEO divides by zero in some of these fields."""
import sys

import numpy as np

lines = open(sys.argv[1]).read().splitlines()
first = next(i for i, line in enumerate(lines) if "m0b" in line) + 1
periods = int(lines[first].split()[3])
heads = [i + 2 for i, line in enumerate(lines) if "iota" in line]
head = min(heads, key=lambda i: abs(float(lines[i].split()[0]) - float(sys.argv[2])))
s, iota, poloidal, toroidal = map(float, lines[head].split()[:4])
modes = []
for line in lines[head + 2:]:
    if len(line.split()) != 6 or "[" in line:
        break
    modes.append([float(x) for x in line.split()])
m, n, r, z, v, b = np.array(modes).T
n = n * periods
# currents [A] to the covariant components of B [T m]; the sign is that of the left-handed angles of the file
g, i = -2e-7 * poloidal * periods, -2e-7 * toroidal

theta, zeta = np.random.default_rng(1).uniform(0, 2 * np.pi, (2, 200))
phase = np.outer(theta, m) - np.outer(zeta, n)
sine, cosine, along = np.sin(phase), np.cos(phase), iota * m - n
dr, dz = -sine @ (along * r), cosine @ (along * z)
dphi = 1 - cosine @ (along * v) * 2 * np.pi / periods
length = np.sqrt(dr**2 + dz**2 + (cosine @ r * dphi) ** 2) * (cosine @ b) / abs(g + iota * i)
if abs(length - 1).max() > 1e-2:
    sys.exit("geometry, field and currents of the file do not fit together")

if iota < 0:
    iota, i, n, z, v = -iota, -i, -n, -z, -v
with open("surface.txt", "w") as out:
    print(len(m), int(m.max()), int(abs(n).max()) // periods, periods, s, iota, g, i, file=out)
    for row in zip(m.astype(int), n.astype(int), r, z, v, b):
        print(*row, file=out)
