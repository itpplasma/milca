"""Spread of a growth rate from random coil errors, and displaced coils to check it.

spread RESULT SIGMA LENGTH   standard deviation of the growth rate in RESULT, the output of
                             nested_equilibrium with coil_growth_file, for coils displaced by
                             independent Gaussian errors of SIGMA (m) in x, y and z with the
                             correlation length LENGTH (m) along the coil
sample RESULT SIGMA LENGTH SEED COILS OUT [REVERSED]
                             one such sample. Writes the MAKEGRID file COILS with its part that
                             keeps the symmetry of the coils and prints the linear change. REVERSED: the
                             file with the opposite displacement
break RESULT SIGMA LENGTH SEED COILS OUT [REVERSED]
                             the same with the part of the sample that breaks the symmetry
second RESULT SIGMA LENGTH OUT REVERSED [OUT REVERSED ...]
                             mean and spread of the growth rate to second order, from a RESULT
                             whose displaced_coils are these files, or COILS and these files. COILS is needed
                             with displaced_nfp, where the mode has more harmonics than that of growth_rate
descend RESULT SIZE COILS OUT
                             the same for the displacement of root mean square SIZE (m) that
                             lowers the growth rate most
towards RESULT RATE LENGTH FIRST COILS OUT [EARLIER ...]
                             next step to the smallest displacement from the coils FIRST that lowers the
                             growth rate to RATE. Smallest: in the norm of the errors of `spread` with
                             the correlation length LENGTH. COILS are the coils of RESULT. The step also
                             keeps the linear growth rates of the results EARLIER at RATE, whose fastest
                             mode can be another one. Limits from the environment: SYMMETRY, largest
                             deviation from quasi-symmetry, for a result with symmetry_surfaces, and
                             DISTANCE (m), smallest distance between the points of two coils
"""
import os
import sys

import numpy as np
from netCDF4 import Dataset


def load(path, value="growth_rate", slope="growth"):
    with Dataset(path) as f:
        f.set_auto_mask(False)
        x, g = (f[k][:] for k in ("coil_points", f"{slope}_coil_points"))
        if x.shape[0] != 3:
            x, g = x.T, g.T
        first = f["coil_first"][:].astype(int) - 1
        return x.T, g.T, np.append(first, x.shape[1]), float(f[value][...]), \
            f[f"{slope}_coil_current"][:]


def covariance(x, sigma, length):
    # Periodic Gaussian process in the arc length, normalised to the variance sigma^2
    step = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    total = step.sum()
    s = np.concatenate([[0], np.cumsum(step)[:-1]])
    d = s[:, None] - s
    c = sum(np.exp(-(d + k * total) ** 2 / (2 * length**2)) for k in range(-3, 4))
    return sigma**2 * c / c[0, 0]


def images(x, periods):
    # Rotations by a field period and the half turn about the x axis, and the points they exchange
    out = []
    for k in range(periods):
        a = 2 * np.pi * k / periods
        turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        for flip in (np.eye(3), np.diag([1.0, -1.0, -1.0])):
            t = turn @ flip
            image = x @ t.T
            near = np.argmin(((image[:, None, :] - x[None]) ** 2).sum(-1), axis=1)
            if np.abs(x[near] - image).max() > 1e-6 * np.abs(x).max():
                sys.exit("the coils do not have the symmetry")
            out.append((near, t))
    return out


def symmetric(x, d, periods):
    # Mean over the images
    return sum(d[near] @ t for near, t in images(x, periods)) / (2 * periods)


def distances(x, first, limit, periods):
    # Smallest distance, and for each point of the coils of half a period with another coil closer
    # than 1.2 limit: both points, distance and direction
    coil = np.repeat(np.arange(len(first) - 1), np.diff(first))
    d = np.linalg.norm(x[:, None] - x, axis=2)
    d[coil[:, None] == coil] = np.inf
    half = first[(len(first) - 1) // (2 * periods)]
    pairs = [(i, int(np.argmin(d[i]))) for i in range(half)]
    return d.min(), [(i, j, d[i, j], (x[i] - x[j]) / d[i, j]) for i, j in pairs if d[i, j] < 1.2 * limit]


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
    if command == "second":
        sigma, length = map(float, sys.argv[3:5])
        files = sys.argv[5:]
        with Dataset(path) as f:
            f.set_auto_mask(False)
            rates = f["displaced_growth_rate"][:]
            v = f["displaced_growth_coil_points"]
            slopes = np.transpose(v[:], [v.dimensions.index(k) for k in ("file", "point", "xyz")])
        if len(rates) > len(files):
            rate, g = rates[0], slopes[0]
            rates, slopes = rates[1:], slopes[1:]
        turns = images(x, periods(files[0]))
        spread = [covariance(x[a:b], sigma, length) for a, b in zip(first[:-1], first[1:])]

        def variance(v):
            # Of v.d for the errors that keep the symmetry of the coils
            v = sum(v[near] @ t for near, t in turns) / len(turns)
            return sum(np.einsum("ia,ij,ja", v[a:b], c, v[a:b])
                       for c, a, b in zip(spread, first[:-1], first[1:]))

        curvature, square = [], []
        for k in range(0, len(files), 2):
            d = points(files[k], first) - x
            hd = (slopes[k] - slopes[k + 1]) / 2
            curvature.append((hd * d).sum())
            square.append(variance(hd))
            print(f"{files[k]}: linear change {(g * d).sum():.5e}, difference of the rates"
                  f" {(rates[k] - rates[k + 1]) / 2:.5e}, curvature from derivatives {curvature[-1]:.4e},"
                  f" from rates {rates[k] + rates[k + 1] - 2 * rate:.4e} 1/s")
        # E d.Hd = tr(H C), E (Hd).C(Hd) = tr(H C H C)
        n = len(curvature)
        error = np.std(curvature, ddof=1) / 2 / n**0.5 if n > 1 else float("nan")
        print(f"mean change {np.mean(curvature) / 2:.4e} +- {error:.1e} 1/s, spread first order"
              f" {variance(g)**0.5:.4e}, second order {(np.mean(square) / 2)**0.5:.4e} 1/s")
        return
    if command == "towards":
        target, length = map(float, sys.argv[3:5])
        origin, coils, out = sys.argv[5:8]
        moved = x - points(origin, first)
        # min |d| with rate_k + g_k.(d - moved_k) <= target and the same for the limits, by
        # d = -sum_k c_k S C g_k with c_k >= 0 from Hildreth's iteration. S keeps the symmetry of the coils.
        start = points(origin, first)
        turns = images(start, periods(coils))
        spread = [covariance(start[a:b], 1.0, length) for a, b in zip(first[:-1], first[1:])]
        rows, room = [], []
        for name in [path, *sys.argv[8:]]:
            xk, gk, _, rk, _ = load(name)
            rows.append(gk)
            room.append(target - rk + (gk * (xk - start)).sum())
        results = len(rows)
        if "SYMMETRY" in os.environ:
            # The deviation is nearly convex in the coils, so that the linear one of every result bounds it from below.
            # That of the newest result alone lets the steps cross the valley back and forth.
            for name in [path, *sys.argv[8:]]:
                xk, gk, _, deviation, _ = load(name, "symmetry_error", "symmetry")
                if name == path:
                    print(f"deviation from quasi-symmetry {deviation:.4e}")
                rows.append(gk)
                room.append(float(os.environ["SYMMETRY"]) - deviation + (gk * (xk - start)).sum())
        if "DISTANCE" in os.environ:
            limit = float(os.environ["DISTANCE"])
            nearest, close = distances(x, first, limit, periods(coils))
            print(f"smallest distance of two coils {nearest:.4f} m, {len(close)} close points")
            for i, j, value, along in close:
                g_ij = np.zeros_like(x)
                g_ij[i], g_ij[j] = -along, along
                rows.append(g_ij)
                room.append(value - limit + (g_ij * moved).sum())
        smooth = []
        for r in rows:
            r = sum(r[near] @ t for near, t in turns) / len(turns)
            smooth.append(np.concatenate([c @ r[a:b] for c, a, b in zip(spread, first[:-1], first[1:])]))
        gram = np.array([[(a * b).sum() for b in smooth] for a in rows])
        size = np.sqrt(np.diag(gram))
        gram /= size[:, None] * size
        room = np.array(room) / size
        c = np.zeros(len(rows))
        for _ in range(20000):
            before = c.copy()
            for k in range(len(c)):
                c[k] = max(0.0, c[k] - room[k] - gram[k] @ c)
            if np.abs(c - before).max() < 1e-10 * np.abs(c).max():
                break
        else:
            print("no displacement meets all limits")
        c /= size
        print("weights of the results", " ".join(f"{v:.2e}" for v in c[:results] / c[:results].sum()))
        d = -sum(v * m for v, m in zip(c, smooth))
        rms = np.sqrt((d**2).sum(axis=1).mean())
        print(f"from the first coils: root mean square {rms:.3e} m,"
              f" largest {np.linalg.norm(d, axis=1).max():.3e} m")
        d -= moved
        d *= min(1.0, float(os.environ.get("STEP", "inf")) / np.sqrt((d**2).sum(axis=1).mean()))
        print(f"linear change {(g * d).sum():.5e} 1/s")
    elif command in ("sample", "break"):
        sigma, length = map(float, sys.argv[3:5])
        rng = np.random.default_rng(int(sys.argv[5]))
        coils, out = sys.argv[6:8]
        d = np.zeros_like(x)
        for a, b in zip(first[:-1], first[1:]):
            w, v = np.linalg.eigh(covariance(x[a:b], sigma, length))
            d[a:b] = v @ (np.sqrt(np.maximum(w, 0))[:, None] * rng.standard_normal((b - a, 3)))
        kept = symmetric(x, d, periods(coils))
        d = kept if command == "sample" else d - kept
        print(f"linear change {(g * d).sum():.5e} 1/s")
        if len(sys.argv) > 8:
            write(coils, sys.argv[8], first, -d)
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


if __name__ == "__main__":
    main()
