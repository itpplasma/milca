#!/usr/bin/env python3
"""Island opened by random coil errors on a rational surface.

usage: resonant_field.py WOUT COILS CURRENT M N SIGMA LENGTH [SAMPLES]

WOUT is the VMEC file of the nested equilibrium, COILS the MAKEGRID file of its coils with the factor CURRENT on their
currents (extcur). The surface has the rotational transform N/M. Every coil is displaced by Gaussian errors of the
standard deviation SIGMA (m) and the correlation length LENGTH (m) as in coil_tolerances.py.

The resonant harmonic of the flux of the coil error dB through the surface, in straight-field-line angles,
    b = 1/(4 pi^2) int dB . (x_theta x x_zeta) exp(-i (M theta* - N zeta)) dtheta dzeta,
opens an island of the full width 4 sqrt(2 |b| / (M |d iota/d psi|)) in the toroidal flux psi over 2 pi. The plasma is
not allowed to respond, which would screen the field.
"""
import sys

import numpy as np
from netCDF4 import Dataset

from coil_tolerances import covariance


def surface(path, iota, nt=48, nz=96):
    # Points, area vectors and straight-field-line angle on the surface around the torus
    with Dataset(path) as f:
        f.set_auto_mask(False)
        ns = int(f["ns"][...])
        full, half = np.linspace(0, 1, ns), (np.arange(1, ns) - 0.5) / (ns - 1)
        profile, psi = f["iotaf"][:], f["phi"][-1] / (2 * np.pi)
        cross = np.flatnonzero((profile[:-1] - iota) * (profile[1:] - iota) <= 0)
        if len(cross) == 0:
            sys.exit("no surface with this rotational transform")
        k = cross[0]
        s = full[k] + (iota - profile[k]) / (profile[k + 1] - profile[k]) * (full[k + 1] - full[k])
        shear = (profile[k + 1] - profile[k]) / (full[k + 1] - full[k]) / psi
        at = lambda grid, c: np.array([np.interp(s, grid, c[:, j]) for j in range(c.shape[1])])
        r, z, lam = at(full, f["rmnc"][:]), at(full, f["zmns"][:]), at(half, f["lmns"][1:])
        m, n = f["xm"][:], f["xn"][:]
    t, p = (a.ravel() for a in np.meshgrid(2 * np.pi * np.arange(nt) / nt, 2 * np.pi * np.arange(nz) / nz,
                                           indexing="ij"))
    a = np.outer(t, m) - np.outer(p, n)
    c, d = np.cos(a), np.sin(a)
    big, rt, rp = c @ r, -d @ (m * r), d @ (n * r)
    zt, zp = c @ (m * z), -c @ (n * z)
    er, ep = np.stack([np.cos(p), np.sin(p), 0 * p], 1), np.stack([-np.sin(p), np.cos(p), 0 * p], 1)
    ez = np.array([0.0, 0.0, 1.0])
    x = big[:, None] * er + (d @ z)[:, None] * ez
    area = np.cross(rt[:, None] * er + zt[:, None] * ez, rp[:, None] * er + big[:, None] * ep + zp[:, None] * ez)
    return x, area / (nt * nz), t + d @ lam, p, s, shear, psi


def coils(path):
    lines = open(path).read().splitlines()
    k = next(i for i, l in enumerate(lines) if l.lower().startswith("mirror")) + 1
    x, current, first = [], [], [0]
    for line in lines[k:]:
        word = line.split()
        if word[0] == "end":
            break
        if len(word) > 4:  # closing point of a coil
            first.append(len(x))
            continue
        x.append([float(w) for w in word[:3]])
        current.append(float(word[3]))
    return np.array(x), np.array(current), first


def segments(a, b, current, x, weight):
    # sum over x of weight . B of the straight segments a -> b (Hanson and Hirshman)
    out = np.empty(len(a), dtype=complex)
    for i in range(0, len(a), 64):
        p, q = x[None] - a[i:i + 64, None], x[None] - b[i:i + 64, None]
        rp, rq = np.linalg.norm(p, axis=2), np.linalg.norm(q, axis=2)
        f = 1e-7 * current[i:i + 64, None] * (rp + rq) / (rp * rq * (rp * rq + (p * q).sum(2)))
        out[i:i + 64] = (np.einsum("ijk,jk->ij", np.cross(p, q), weight) * f).sum(1)
    return out


def main():
    wout, path = sys.argv[1:3]
    factor, m, n, sigma, length = float(sys.argv[3]), *map(int, sys.argv[4:6]), *map(float, sys.argv[6:8])
    x, area, theta, zeta, s, shear, psi = surface(wout, n / m)
    points, current, first = coils(path)
    current = factor * current
    weight = area * np.exp(-1j * (m * theta - n * zeta))[:, None]
    after = np.concatenate([np.roll(np.arange(a, b), -1) for a, b in zip(first[:-1], first[1:])])
    before = np.argsort(after)

    def harmonic(y):
        return segments(y, y[after], current, x, weight).sum()

    def width(b):
        return 4 * np.sqrt(2 * np.abs(b) / (m * abs(shear))) / abs(psi)

    start = harmonic(points)
    print(f"iota = {n}/{m} at s = {s:.4f}, d iota/ds = {shear * psi:.4f}")
    print(f"harmonic of the coils without errors {abs(start):.2e} Wb")
    # Only the two segments next to a point change with it.
    slope, h = np.empty(points.shape, dtype=complex), 1e-3
    for j in range(3):
        e = h * np.eye(3)[j]
        two = [segments(points[before], points + v, current[before], x, weight)
               + segments(points + v, points[after], current, x, weight) for v in (e, -e)]
        slope[:, j] = (two[0] - two[1]) / (2 * h)
    blocks = [covariance(points[a:b], sigma, length) for a, b in zip(first[:-1], first[1:])]
    each = [np.einsum("ia,ij,ja", slope[a:b], c, slope[a:b].conj()).real
            for a, b, c in zip(first[:-1], first[1:], blocks)]
    spread = np.sqrt(sum(each))
    for k in range(4):
        print(f"coil {k + 1}: {np.sqrt(each[k]):.3e} Wb")
    print(f"all coils: root mean square {spread:.3e} Wb, island width in s {width(spread):.4f}")
    if len(sys.argv) > 8:
        rng, exact, linear = np.random.default_rng(1), [], []
        roots = []
        for c in blocks:
            w, v = np.linalg.eigh(c)
            roots.append(v * np.sqrt(np.maximum(w, 0)))
        for _ in range(int(sys.argv[8])):
            d = np.concatenate([r @ rng.standard_normal((len(r), 3)) for r in roots])
            exact.append(harmonic(points + d) - start)
            linear.append((slope * d).sum())
        exact, linear = np.abs(exact), np.abs(np.array(linear) - np.array(exact))
        print(f"{len(exact)} displaced coil sets: root mean square {np.sqrt((exact**2).mean()):.3e} Wb,"
              f" largest error of the derivative {linear.max():.1e} Wb")
        print(f"island width in s: median {np.median(width(exact)):.4f}, 95 % below {np.quantile(width(exact), .95):.4f}")


if __name__ == "__main__":
    main()
