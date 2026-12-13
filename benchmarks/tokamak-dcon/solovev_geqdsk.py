#!/usr/bin/env python3
"""Solov'ev equilibrium as a G-EQDSK file, read by MILCA and DCON alike.

psi = c [(X^2 - 1)^2/4 + Q X^2 Z^2 + d Z^2], X = R/R0, Z = z/R0, R0 = 1 m,
d = 1/kappa^2 - Q, so that Delta* psi = 2c (1 + Q) X^2 + 2 c d:
-mu0 p' = 2 c (1 + Q), F F' = -2 c d, F(axis) = F0 = 1 T m. kappa is the
elongation at the axis. Q = 1/kappa^2 (d = 0) is the Solov'ev torus of
Gruber et al. (1981), Eq. (2.7), with E = kappa; a smaller Q moves current
from p' to F F' and lowers beta_p.
The plasma boundary psi = c a^2 is the surface psin = WALL; the grid and the
profiles continue the analytic solution to psin = 1 with p = 0 there.
q0 = F0 kappa/(2 c) fixes c.

Usage: solovev_geqdsk.py kappa a q0 Q out.geqdsk [nw]
"""
import math
import sys

MU0 = 4e-7 * math.pi
WALL = 0.8


def main():
    kappa, a, q0, qz = (float(x) for x in sys.argv[1:5])
    d = 1 / kappa**2 - qz
    path = sys.argv[5]
    nw = int(sys.argv[6]) if len(sys.argv) > 6 else 257
    f0 = 1.0
    c = f0 * kappa / (2 * q0)
    psis = c * a * a
    psie = psis / WALL

    def psi(x, z):
        return c * ((x * x - 1) ** 2 / 4 + qz * x * x * z * z + d * z * z)

    xl = math.sqrt(max(1 - 2.4 * a, 0.05))
    xr = math.sqrt(1 + 2.4 * a)
    # Height of the psin = 1 surface; it must stay closed (Q X^2 + d > 0).
    zmax = 0.0
    for i in range(1001):
        x2 = (xl + (xr - xl) * i / 1000) ** 2
        rest = psie / c - (x2 - 1) ** 2 / 4
        if rest > 0:
            if qz * x2 + d <= 0:
                sys.exit("open psin = 1 surface: decrease a or raise Q")
            zmax = max(zmax, math.sqrt(rest / (qz * x2 + d)))
    zh = 1.2 * zmax
    nh = nw
    rs = [xl + (xr - xl) * i / (nw - 1) for i in range(nw)]
    zs = [-zh + 2 * zh * j / (nh - 1) for j in range(nh)]
    pn = [i / (nw - 1) for i in range(nw)]
    pp = -2 * c * (1 + qz) / MU0
    ffp = -2 * c * d
    fpol = [math.sqrt(f0 * f0 + 2 * ffp * psie * s) for s in pn]
    pres = [-pp * psie * (1 - s) for s in pn]

    # Boundary psin = 1 by bisection along rays from the axis.
    nb = 129
    bound = []
    for j in range(nb):
        t = 2 * math.pi * j / (nb - 1)
        lo, hi = 0.0, 0.0
        while True:
            hi += 0.01
            x, z = 1 + hi * math.cos(t), hi * math.sin(t)
            if x <= 0 or psi(x, z) > psie:
                break
        for _ in range(60):
            mid = (lo + hi) / 2
            if psi(1 + mid * math.cos(t), mid * math.sin(t)) > psie:
                hi = mid
            else:
                lo = mid
        bound.append((1 + lo * math.cos(t), lo * math.sin(t)))

    # Toroidal current: the area integral of Delta* psi/(mu0 R) inside psin = 1.
    ip = 0.0
    dr, dz = rs[1] - rs[0], zs[1] - zs[0]
    for x in rs:
        for z in zs:
            if psi(x, z) < psie:
                ip += (2 * c * (1 + qz) * x * x + 2 * c * d) / (MU0 * x) * dr * dz

    def block(values):
        out = []
        for i in range(0, len(values), 5):
            out.append("".join(f"{v:16.9e}" for v in values[i:i + 5]))
        return "\n".join(out) + "\n"

    with open(path, "w") as fh:
        head = f"SOLOVEV k={kappa:g} a={a:g} q0={q0:g} Q={qz:g}"[:48]
        fh.write(f"{head:<48s}{0:4d}{nw:4d}{nh:4d}\n")
        fh.write(block([xr - xl, 2 * zh, 1.0, xl, 0.0]))
        fh.write(block([1.0, 0.0, 0.0, psie, f0]))
        fh.write(block([ip, 0.0, 0.0, 1.0, 0.0]))
        fh.write(block([0.0, 0.0, psie, 0.0, 0.0]))
        fh.write(block(fpol))
        fh.write(block(pres))
        fh.write(block([ffp] * nw))
        fh.write(block([pp] * nw))
        fh.write(block([psi(x, z) for z in zs for x in rs]))
        fh.write(block([0.0] * nw))  # q, not used by either reader
        fh.write(f"{nb:5d}{nb:5d}\n")
        flat = [v for pt in bound for v in pt]
        fh.write(block(flat))
        fh.write(block(flat))


if __name__ == "__main__":
    main()
