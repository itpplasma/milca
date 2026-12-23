"""Triangulated conductors for the comparison of MILCA with ThinCurr.

usage: python3 meshes.py CASE N FILE
CASE plate, cylinder, torus, port or parts, N the number of cells along the short side.
FILE gets the number of vertices and triangles, the vertices in metres and the triangles.

plate     1 m x 1.5 m, cylinder radius 0.5 m and length 1.5 m, open at both ends
torus     major radius 3 m, minor radius 1 m
port      the torus with one opening of a quarter of the poloidal and an eighth of the toroidal turn, outside
parts     the torus cut into two halves with gaps of an eighth of the toroidal turn
"""
import sys

import numpy as np


def grid(nu, nv, point, wrap_u, wrap_v, kept=lambda i, j: True):
    mu, mv = nu if wrap_u else nu + 1, nv if wrap_v else nv + 1
    x = np.array([point(i / nu, j / nv) for j in range(mv) for i in range(mu)])
    t = []
    for j in range(nv):
        for i in range(nu):
            if kept(i, j):
                a, b = i + mu * j, (i + 1) % mu + mu * j
                c, d = (i + 1) % mu + mu * ((j + 1) % mv), i + mu * ((j + 1) % mv)
                t += [(a, b, c), (a, c, d)]
    used = np.unique(t)
    new = np.full(len(x), -1)
    new[used] = np.arange(len(used))
    return x[used], new[np.array(t)]


def torus(u, v):
    r = 3 + np.cos(2 * np.pi * u)
    return r * np.cos(2 * np.pi * v), r * np.sin(2 * np.pi * v), np.sin(2 * np.pi * u)


def mesh(case, n):
    if case == "plate":
        return grid(n, 3 * n // 2, lambda u, v: (u - 0.5, 1.5 * (v - 0.5), 0.0), False, False)
    if case == "cylinder":
        return grid(2 * n, n, lambda u, v: (0.5 * np.cos(2 * np.pi * u), 0.5 * np.sin(2 * np.pi * u), 1.5 * (v - 0.5)),
                    True, False)
    nv = 2 * n
    kept = {
        "torus": lambda i, j: True,
        # Cells centred on theta = 0 and phi = 0
        "port": lambda i, j: not (min(i, n - 1 - i) < n // 8 and min(j, nv - 1 - j) < nv // 16),
        "parts": lambda i, j: not (min(j, nv - 1 - j) < nv // 16 or abs(j + 0.5 - nv / 2) < nv // 16),
    }[case]
    return grid(n, nv, torus, True, True, kept)


if __name__ == "__main__":
    x, t = mesh(sys.argv[1], int(sys.argv[2]))
    with open(sys.argv[3], "w") as f:
        f.write("%d %d\n" % (len(x), len(t)))
        np.savetxt(f, x, "%.17g")
        np.savetxt(f, t + 1, "%d")
