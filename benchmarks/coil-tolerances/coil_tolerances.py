"""Spread of a growth rate from random coil errors, and displaced coils to check it.

spread RESULT SIGMA LENGTH   standard deviation of the growth rate in RESULT, the output of
                             nested_equilibrium with coil_growth_file, for coils displaced by
                             independent Gaussian errors of SIGMA (m) in x, y and z with the
                             correlation length LENGTH (m) along the coil
sample RESULT SIGMA LENGTH SEED COILS OUT
                             one such sample. Writes the MAKEGRID file COILS with its part that
                             keeps the symmetry of the coils and prints the linear change
descend RESULT SIZE COILS OUT
                             the same for the displacement of root mean square SIZE (m) that
                             lowers the growth rate most
towards RESULT RATE LENGTH FIRST COILS OUT [EARLIER ...]
                             next step to the smallest displacement from the coils FIRST that lowers the
                             growth rate to RATE. Smallest: in the norm of the errors of `spread` with
                             the correlation length LENGTH. COILS are the coils of RESULT. The step also
                             keeps the linear growth rates of the results EARLIER at RATE, whose fastest
                             mode can be another one
"""
import sys

import numpy as np
from netCDF4 import Dataset


def load(path):
    with Dataset(path) as f:
        f.set_auto_mask(False)
        x, g = (f[k][:] for k in ("coil_points", "growth_coil_points"))
        if x.shape[0] != 3:
            x, g = x.T, g.T
        first = f["coil_first"][:].astype(int) - 1
        return x.T, g.T, np.append(first, x.shape[1]), float(f["growth_rate"][...]), \
            f["growth_coil_current"][:]


def covariance(x, sigma, length):
    # Periodic Gaussian process in the arc length, normalised to the variance sigma^2
    step = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    total = step.sum()
    s = np.concatenate([[0], np.cumsum(step)[:-1]])
    d = s[:, None] - s
    c = sum(np.exp(-(d + k * total) ** 2 / (2 * length**2)) for k in range(-3, 4))
    return sigma**2 * c / c[0, 0]


def symmetric(x, d, periods):
    # Mean over the rotations by a field period and the half turn about the x axis
    out = np.zeros_like(d)
    for k in range(periods):
        a = 2 * np.pi * k / periods
        turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        for flip in (np.eye(3), np.diag([1.0, -1.0, -1.0])):
            t = turn @ flip
            image = x @ t.T
            near = np.argmin(((image[:, None, :] - x[None]) ** 2).sum(-1), axis=1)
            if np.abs(x[near] - image).max() > 1e-6 * np.abs(x).max():
                sys.exit("the coils do not have the symmetry")
            out += d[near] @ t
    return out / (2 * periods)


def write(coils, out, first, d):
    # Points of a coil are the lines after its predecessor. The last one closes it.
    lines = open(coils).read().splitlines()
    start = next(i for i, l in enumerate(lines) if l.lower().startswith("mirror")) + 1
    k = start
    for a, b in zip(first[:-1], first[1:]):
        for j in [*range(a, b), a]:
            word = lines[k].split()
            word[:3] = (f"{float(w) + e:.16e}" for w, e in zip(word[:3], d[j]))
            lines[k] = " ".join(word)
            k += 1
    if not lines[k].startswith("end"):
        sys.exit("the points of the coils file are not those of the result")
    open(out, "w").write("\n".join(lines) + "\n")


def points(coils, first):
    lines = open(coils).read().splitlines()
    k = next(i for i, l in enumerate(lines) if l.lower().startswith("mirror")) + 1
    x = []
    for a, b in zip(first[:-1], first[1:]):
        x += [[float(w) for w in lines[k + j].split()[:3]] for j in range(b - a)]
        k += b - a + 1
    return np.array(x)


def periods(coils):
    return int(open(coils).readline().split()[1])


def main():
    command, path = sys.argv[1:3]
    x, g, first, rate, current = load(path)
    print(f"growth rate {rate:.5e} 1/s")
    if command == "spread":
        sigma, length = map(float, sys.argv[3:5])
        variance = [np.einsum("ia,ij,ja", g[a:b], covariance(x[a:b], sigma, length), g[a:b])
                    for a, b in zip(first[:-1], first[1:])]
        for k, (v, c) in enumerate(zip(variance, current)):
            shift = np.linalg.norm(g[first[k]:first[k + 1]].sum(axis=0))
            print(f"coil {k + 1:3d}  spread {v**0.5:.3e} 1/s, rigid shift {shift * 1e-3:.3e} 1/s"
                  f" per mm, current {c * 1e-2:.3e} 1/s per %")
        print(f"all coils: spread {sum(variance)**0.5:.4e} 1/s, {sum(variance)**0.5 / rate:.2e}"
              " of the growth rate")
        return
    if command == "towards":
        target, length = map(float, sys.argv[3:5])
        origin, coils, out = sys.argv[5:8]
        moved = x - points(origin, first)
        # min |d| with rate_k + g_k.(d - moved_k) <= target, by d = -sum_k c_k S C g_k with c_k >= 0
        # from Hildreth's iteration. S keeps the symmetry of the coils.
        start = points(origin, first)
        rows, smooth, room = [], [], []
        for name in [path, *sys.argv[8:]]:
            xk, gk, _, rk, _ = load(name)
            sk = np.concatenate([covariance(start[a:b], 1.0, length) @ gk[a:b]
                                 for a, b in zip(first[:-1], first[1:])])
            rows.append(gk)
            smooth.append(symmetric(start, sk, periods(coils)))
            room.append(target - rk + (gk * (xk - start)).sum())
        gram = np.array([[(a * b).sum() for b in smooth] for a in rows])
        c = np.zeros(len(rows))
        for _ in range(20000):
            for k in range(len(c)):
                c[k] = max(0.0, c[k] - (room[k] + gram[k] @ c) / gram[k, k])
        print("weights of the results", " ".join(f"{v:.2e}" for v in c / c.sum()))
        d = -sum(v * m for v, m in zip(c, smooth))
        rms = np.sqrt((d**2).sum(axis=1).mean())
        print(f"from the first coils: root mean square {rms:.3e} m,"
              f" largest {np.linalg.norm(d, axis=1).max():.3e} m")
        d -= moved
        print(f"linear change {(g * d).sum():.5e} 1/s")
    elif command == "sample":
        sigma, length = map(float, sys.argv[3:5])
        rng = np.random.default_rng(int(sys.argv[5]))
        coils, out = sys.argv[6:8]
        d = np.zeros_like(x)
        for a, b in zip(first[:-1], first[1:]):
            w, v = np.linalg.eigh(covariance(x[a:b], sigma, length))
            d[a:b] = v @ (np.sqrt(np.maximum(w, 0))[:, None] * rng.standard_normal((b - a, 3)))
        d = symmetric(x, d, periods(coils))
        print(f"linear change {(g * d).sum():.5e} 1/s")
    else:
        size = float(sys.argv[3])
        coils, out = sys.argv[4:6]
        # Displacement per length of the coil. A shift along the coil changes nothing.
        step = np.concatenate([np.linalg.norm(np.roll(x[a:b], -1, axis=0) - np.roll(x[a:b], 1, axis=0),
                                              axis=1) / 2 for a, b in zip(first[:-1], first[1:])])
        d = -symmetric(x, g / step[:, None], periods(coils))
        d *= size / np.sqrt((step[:, None] * d**2).sum() / step.sum())
        print(f"linear change {(g * d).sum():.5e} 1/s")
    write(coils, out, first, d)
    print(f"displacement: root mean square {np.sqrt((d**2).sum(axis=1).mean()):.3e} m,"
          f" largest {np.linalg.norm(d, axis=1).max():.3e} m")


main()
