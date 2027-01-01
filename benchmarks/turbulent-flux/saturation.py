"""Saturation rules for stellarators against nonlinear runs, from the modes of line_modes.f90 (README.md).

    uv run --no-project --with numpy,scipy,scikit-learn python -I saturation.py GX_TABLE GX_CASES GX_OUTPUT [DEVICE CASES OUTPUT]...

The sets of runs are the five classes of equilibria of GX and the stella runs of a DEVICE, apart for kinetic and
Boltzmann electrons. The constant of a rule is the mean over the sets of their median deviation, so that the lines
of a class do not outweigh a device. The error of a set uses the constant of all sets of other devices and classes.
"""
import csv
import glob
import gzip
import pathlib
import sys

import numpy as np

KY = np.array([.05, .1, .15, .2, .27, .35, .47, .62, .8, 1.05, 1.4])
STEP = np.zeros(KY.size)
STEP[:-1] += np.diff(np.log(KY)) / 2
STEP[1:] += np.diff(np.log(KY)) / 2
UNIT = 2 * 2**.5  # thermal speed sqrt(2 T/m) in the flux unit of stella
CLASSES = ("GX random shapes", "GX planar heliotrons", "GX heliotrons", "GX QUASR, vacuum", "GX QUASR, pressure")
FLOOR = {"gx": .5, "stella": .3 * UNIT}
# columns of line_modes.f90
KX, KYS, MODE, GAMMA, OMEGA, WI, WE, PARTICLES, LENGTH, KPERP, KPERPB, BREADTH, ALONG = range(13)


class Runs:
    def __init__(self, cases, pattern):
        raw = pathlib.Path(cases).read_bytes()
        count, points, species = np.frombuffer(raw[:12], np.int32)
        head = np.frombuffer(raw[12:], float).reshape(count, -1)
        line = head[:, 2:2 + 8 * points].reshape(count, points, 8)
        weight = 1 / line[:, :, 0]
        self.breadth = (np.sqrt(line[:, :, 1]) * weight).sum(1) / weight.sum(1)
        self.turn = head[:, 1] * points / head[:, 0]
        rows, done = [], set()
        for name in glob.glob(pattern):
            for text in gzip.open(name, "rt"):
                part = text.strip().split(",")
                done.add(int(part[0]))
                if part[1] != "total":
                    rows.append([float(x) for x in part])
        rows = np.array(rows)
        self.case, self.m = rows[:, 0].astype(int) - 1, rows[:, 1:].T
        self.done, self.count = np.array(sorted(done)) - 1, count
        ky = np.argmin(abs(np.log(self.m[KYS])[:, None] - np.log(KY)), 1)
        place = (self.case * KY.size + ky) * 9 + np.round(self.m[KX] * 4).astype(int)
        self.place, self.inverse = np.unique(place, return_inverse=True)
        square = np.bincount(self.inverse, self.m[GAMMA]**2)
        self.share = self.m[GAMMA]**2 / square[self.inverse]

    def flux(self, intensity):
        """Heat of ions and electrons: k_x with most heat at every k_y, integral over ln k_y"""
        part = [np.bincount(self.inverse, self.share * self.m[w] * intensity) for w in (WI, WE)]
        order = np.lexsort((part[0] + part[1], self.place // 9))
        spot = self.place[order] // 9
        best = order[np.r_[spot[1:] != spot[:-1], True]]
        spot = self.place[best] // 9
        return [np.bincount(spot // KY.size, STEP[spot % KY.size] * p[best], minlength=self.count) for p in part]


def rules(r):
    m, width = r.m, r.breadth[r.case]
    ion = m[GAMMA]**2 + np.maximum(m[OMEGA], 0)**2
    return {
        "(gamma/k)^2 l, rule of tokamaks": (m[GAMMA] / m[KYS])**2 * m[LENGTH] / r.turn[r.case],
        "gamma <|grad x|^2>/k^2": m[GAMMA] * m[BREADTH] / m[KYS]**2,
        "(gamma^2 + omega_+^2)/k^2": ion / m[KYS]**2,
        "(gamma^2 + omega_+^2)/k": ion / m[KYS],
        "gamma^2 <|grad x|>/k": m[GAMMA]**2 * width / m[KYS],
        "(gamma^2 + omega_+^2) <|grad x|>/k": ion * width / m[KYS],
        "rule of stellarators": ion * width / m[KYS] * m[GAMMA] / (m[GAMMA] + .3 * np.sqrt(ion)),
    }


def stella(device, count, scale):
    """Heat of ions and electrons in the order of turbulent_flux_runs.f90"""
    found = {}
    for r in csv.DictReader(open(pathlib.Path(__file__).with_name("stella.csv"))):
        if abs(2 * float(r["fprim"]) - round(2 * float(r["fprim"]))) > .1:
            continue  # a/L_n = 0.25 and 0.75 of W7-X lie between the cases
        found[r["device"], r["electrons"], r["flux"], round(float(r["tprim_i"])), round(float(r["tprim_e"])),
              round(2 * float(r["fprim"]))] = float(r["value"]) * UNIT * scale
    heat = np.full((2, count), np.nan)
    for case in range(count):
        drive, density = divmod(case, 9)
        kind = "adiabatic" if drive == 3 else "kinetic"
        for j, flux in enumerate(("Qi", "Qe")[:1 if drive == 3 else 2]):
            heat[j, case] = found.get((device, kind, flux, (3, 3, 0, 3)[drive], (0, 3, 0, 0)[drive], density), np.nan)
    return heat


def rms(x):
    return np.exp(np.sqrt(np.mean(np.square(x))))


def compare(sets, name):
    """sets: label -> (family, list of logarithms of the ratio to the nonlinear flux)"""
    centre = {k: np.mean([np.median(v) for v in logs]) for k, (_, logs) in sets.items()}
    print(f"\n{name}: C = {np.exp(-np.mean(list(centre.values()))):.3g}")
    square = []
    for k, (family, logs) in sets.items():
        rest = np.mean([centre[j] for j, (other, _) in sets.items() if other != family])
        square += [np.mean((v - rest)**2) for v in logs]
        print(f"  {k:22} runs {logs[0].size:4}  median ratio {' / '.join(f'{np.exp(np.median(v - rest)):.2f}' for v in logs):12}"
              f" rms factor {' / '.join(f'{rms(v - rest):.2f}' for v in logs)}")
    print(f"  mean over the sets: rms factor {np.exp(np.sqrt(np.mean(square))):.2f}")
    return np.exp(-np.mean(list(centre.values())))


def bound(r, table, heat):
    """Error of a regression with all modes as input: what the linear spectra determine at best"""
    from sklearn.ensemble import ExtraTreesRegressor
    from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
    rule = r.flux(rules(r)["rule of stellarators"])[0]
    take = np.flatnonzero((heat > FLOOR["gx"]) & (rule > 0) & np.isin(np.arange(r.count), r.done))
    modes = np.zeros((r.count, KY.size, 8))
    order = np.argsort(r.m[GAMMA])
    ky = np.argmin(abs(np.log(r.m[KYS])[:, None] - np.log(KY)), 1)
    for j, column in enumerate((GAMMA, OMEGA, WI, BREADTH, LENGTH, KPERP, ALONG, KX)):
        modes[r.case[order], ky[order], j] = r.m[column][order]
    number = {k: np.array([float(t[k]) for t in table]) for k in ("tprim", "fprim", "class", "equilibrium")}
    x = np.c_[np.log(np.maximum(rule, 1e-9)), number["tprim"], number["fprim"], modes.reshape(r.count, -1)][take]
    y = np.log(heat[take] / rule[take])
    for label, split, group in (("equilibria", GroupKFold(10), "equilibrium"), ("classes", LeaveOneGroupOut(), "class")):
        guess = np.zeros(y.size)
        for a, b in split.split(x, y, number[group][take]):
            guess[b] = ExtraTreesRegressor(600, min_samples_leaf=2, max_features=.4, n_jobs=4, random_state=1).fit(
                x[a], y[a]).predict(x[b])
        print(f"regression with all modes, {label} left out: rms factor {rms(y - guess):.2f} of {y.size} runs")


def main():
    table = list(csv.DictReader(open(sys.argv[1])))
    gx = Runs(sys.argv[2], sys.argv[3])
    heat = np.array([float(t["heat"]) for t in table])
    group = np.array([int(t["class"]) for t in table])
    known = np.isin(np.arange(gx.count), gx.done)
    devices = [(sys.argv[k], Runs(*sys.argv[k + 1:k + 3])) for k in range(4, len(sys.argv), 3)]
    for scaled in (False, True):
        print("\n# stella fluxes" + (" times <|grad x|>, if its flux is over this mean" if scaled else ""))
        for rule in rules(gx):
            sets, ratio = {}, gx.flux(rules(gx)[rule])[0] / heat
            for k in range(5):
                take = known & (group == k) & (heat > FLOOR["gx"]) & (ratio > 0)
                sets[CLASSES[k]] = (k, [np.log(ratio[take])])
            for device, r in devices:
                published = stella(device, r.count, r.breadth[0] if scaled else 1)
                flux = r.flux(rules(r)[rule])
                drive = np.arange(r.count) // 9
                for kind, member in (("Boltzmann", drive == 3), ("kinetic", drive < 3)):
                    logs = [np.log(f[take] / q[take]) for f, q in zip(flux, published)
                            if (take := member & np.isin(np.arange(r.count), r.done) & (q > FLOOR["stella"]) & (f > 0)).any()]
                    if logs and logs[0].size > 1:
                        sets[f"{device} {kind}"] = (device, logs)
            constant = compare(sets, rule)
            if not scaled:
                edges = (-np.inf, .01, .1, .5, 2, 10, np.inf)
                for low, high in zip(edges, edges[1:]):
                    take = known & (heat > low) & (heat <= high)
                    print(f"  GX flux {low:5} to {high:4}: {take.sum():4} runs, median {np.median(heat[take]):8.3f}, rule"
                          f" {constant * np.median((ratio * heat)[take]):8.3f}")
    bound(gx, table, heat)


if __name__ == "__main__":
    main()
