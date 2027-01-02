#!/usr/bin/env python3
"""Width and phase of the 5/5 island in the field of the W7-X coils.

    island_of_coil_field.py --fraction F [--steps N] [--turns T]

Follows lines of the Biot-Savart field with N steps of RK4 per field period. The edges are
the last lines on Z = 0 at phi = 0 that stay with the O line for T turns. Prints the O line in
the five field periods and the angle 5 atan2(Z, R - R_axis) of its crossings, the phase.
"""
import argparse

import numpy as np
from field_vs_biot_savart import NFP, field_cyl, w7x_field


def period(field, y, steps):
    h = 2 * np.pi / NFP / steps

    def slope(phi, y):
        b = field_cyl(field, y[0], np.full(y.shape[1], phi), y[1])
        return y[0] * np.array([b[:, 0], b[:, 2]]) / b[:, 1]

    for k in range(steps):
        p = k * h
        a = slope(p, y)
        b = slope(p + h / 2, y + h / 2 * a)
        c = slope(p + h / 2, y + h / 2 * b)
        d = slope(p + h, y + h * c)
        y = y + h / 6 * (a + 2 * b + 2 * c + d)
    return y


def closed(field, r, periods, steps):
    """Line through (R, 0) near r that closes after periods field periods, with its tangent map."""
    x = np.array([r, 0.0])
    for _ in range(12):
        e = 1e-5
        y = x[:, None] + e * np.array([[0, 1, -1, 0, 0], [0, 0, 0, 1, -1]])
        for _ in range(periods):
            y = period(field, y, steps)
        m = np.array([(y[:, 1] - y[:, 2]), (y[:, 3] - y[:, 4])]).T / (2 * e)
        dx = np.linalg.solve(m - np.eye(2), x - y[:, 0])
        x = x + dx
        if np.abs(dx).max() < 1e-11:
            break
    return x, (2 - np.trace(m)) / 4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fraction", type=float, required=True)
    ap.add_argument("--steps", type=int, default=40)
    ap.add_argument("--turns", type=int, default=200)
    ap.add_argument("--start", type=float, nargs=3, default=(6.19, 6.235, 6.28), help="R inside, in and outside the island")
    a = ap.parse_args()
    field = w7x_field(a.fraction)
    axis = closed(field, 5.95, 1, a.steps)[0]
    o, residue = closed(field, a.start[1], NFP, a.steps)
    print(f"axis R {axis[0]:.7f} m   O line R {o[0]:.7f} Z {o[1]:.1e} m  residue {residue:.5e}")
    y = o[:, None]
    for k in range(NFP):
        y = period(field, y, a.steps)
        print(f"  after {k + 1} periods R {y[0, 0]:.7f} Z {y[1, 0]:.7f}  5 theta {5 * np.arctan2(y[1, 0], y[0, 0] - axis[0]) % (2 * np.pi):.6f}")

    def trapped(r):
        y = np.array([r, 0 * r])
        last, turn = np.zeros(r.size), np.zeros(r.size)
        low, high = np.zeros(r.size), np.zeros(r.size)
        for k in range(a.turns * NFP):
            y = period(field, y, a.steps)
            t = np.arctan2(y[1], y[0] - axis[0])
            # one field period turns an island line by a fifth of 2 pi, with the sign of the O line
            turn += (t - last - 2 * np.pi * sense / NFP + np.pi) % (2 * np.pi) - np.pi
            last = t
            low, high = np.minimum(low, turn), np.maximum(high, turn)
        return high - low < 2 * np.pi

    y = period(field, o[:, None], a.steps)
    sense = 1 if y[1, 0] > 0 else -1
    edges = [[a.start[0], o[0]], [a.start[2], o[0]]]
    for _ in range(4):
        grid = np.array([np.linspace(*e, 22) for e in edges])
        inside = trapped(grid.ravel()).reshape(grid.shape)
        for j in range(2):
            k = np.argmax(inside[j])
            edges[j] = [grid[j, k - 1], grid[j, k]]
    e = np.mean(edges, axis=1)
    print(f"edges R {e[0]:.6f} {e[1]:.6f} m  width {e[1] - e[0]:.6f} m")


if __name__ == "__main__":
    main()
