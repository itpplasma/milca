"""Heat fluxes of (I8) and of TGLF at the measured gradients of discharges against the power balance.

usage: channel_fluxes.py decks GACODE DATABASE > FILE.nml        input of benchmark_fast_ions and tglf.py
       channel_fluxes.py compare GACODE DATABASE MILCA.csv [TGLF.csv ...]        needs numpy, like decks

GACODE: checkout of https://github.com/gafusion/gacode, whose profiles_gen/sample_data holds the profiles and
the power densities of two DIII-D discharges. DATABASE: directory of ../profile-transport/profile_database.py with
those of the ITPA profile database, whose ions are deuterium and the carbon of the mean effective charge, as in profile_transport. No coefficient was fitted to these discharges. Units: fluxes over
n_e T_e c_s (rho_s/a)^2, c_s = (T_e/m_D)^(1/2), rho_s in B_unit = q/r dpsi/dr, a the half width of the last surface.
"""
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "profile-transport"))
import profile_database  # noqa: E402

DISCHARGES = {"128913": "1_iterdb", "141397": "2_iterdbnc"}
RADII = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
E, MU0, EPS0, ME, MP = 1.602176634e-19, 4e-7 * math.pi, 8.8541878128e-12, 9.1093837e-31, 1.67262192e-27
MD = 2 * MP
#: beta, flow, factors on the gradients of T_e and T_i
VARIANTS = {"electrostatic": (0, 0, 1, 1), "magnetic": (1, 0, 1, 1), "flow": (1, 1, 1, 1),
            "Te+20%": (1, 1, 1.2, 1), "Ti+20%": (1, 1, 1, 1.2), "both-20%": (1, 1, 0.8, 0.8)}


class Discharge:
    def __init__(self, root, name):
        table, key = {}, None
        for row in open(pathlib.Path(root) / "profiles_gen/sample_data" / DISCHARGES[name] / "input.gacode.check"):
            if row.startswith("#"):
                key = row[1:].split("|")[0].strip()
                table[key] = []
            elif key:
                table[key].append(row.split())
        n = int(table["nexp"][0][0])
        self.data = {k: np.array([[float(x) for x in row[1:]] for row in v]) for k, v in table.items() if k and len(v) == n}
        self.charge = [float(x) for x in table["z"][0]]
        self.mass = [float(x) for x in table["mass"][0]]
        self.fast = ["fast" in x for x in table["type"][0]]
        self.r = self("rmin")
        self.a = self.r[-1]

    def __call__(self, name, column=0):
        return self.data[name][:, column] if name in self.data else np.zeros(len(self.data["rmin"]))

    def local(self, values, r):
        """Value and derivative in r/a at r/a by a parabola through the points within 0.08."""
        x = self.r / self.a - r
        near = abs(x) < 0.08
        c = np.polyfit(x[near], values[near], 2)
        return c[2], c[1]

    def surface(self, r):
        get = lambda name, **k: self.local(self(name, **k), r)
        q, dq = self.local(abs(self("q")), r)
        kappa, dkappa = get("kappa")
        delta, ddelta = get("delta")
        major, shift = self.local(self("rmaj") / self.a, r)
        _, dpsi = self.local(self("polflux"), r)
        field = q / r * abs(dpsi) / self.a**2
        return dict(r=r, major=major, q=q, shear=r * dq / q, shift=shift, kappa=kappa, s_kappa=r * dkappa / kappa,
                    delta=delta, s_delta=r * ddelta), field

    def volume(self):
        """Volume of the up-down symmetric shape at all radii."""
        t = np.linspace(0, 2 * np.pi, 721)
        v = []
        for r, major, kappa, delta in zip(self.r, self("rmaj"), self("kappa"), self("delta")):
            x = major + r * np.cos(t + math.asin(delta) * np.sin(t))
            v.append(np.pi * np.trapezoid(x**2, kappa * r * np.sin(t)))
        return np.abs(v)

    def power(self):
        """Power through the surfaces [W], electrons and ions. The radiated power is negative in these files."""
        electrons = self("qohme") + self("qbeame") - abs(self("qbrem")) - self("qei") + self("qione")
        ions = self("qbeami") + self("qei") + self("qioni") + self("qcxi")
        v = self.volume()
        out = []
        for p in (electrons, ions):
            out.append(np.concatenate([[0], np.cumsum((p[1:] + p[:-1]) / 2 * np.diff(v))]) * 1e6)
        return out

    def units(self, r):
        """Temperature [J], density [1/m^3], c_s [m/s] and flux unit [W/m^2]."""
        _, field = self.surface(r)
        te, ne = self.local(self("te"), r)[0] * 1e3 * E, self.local(self("ne"), r)[0] * 1e19
        cs = math.sqrt(te / MD)
        return te, ne, cs, ne * te * cs * (cs * MD / (E * field) / self.a) ** 2, field

    def balance(self, r):
        """Measured fluxes of electrons and ions: power over dV/dr."""
        _, slope = self.local(self.volume(), r)
        return [self.local(p, r)[0] / (slope / self.a) / self.units(r)[3] for p in self.power()]


class Archived(Discharge):
    """A discharge of the ITPA profile database in the same form."""

    def __init__(self, folder, label, fast=False):
        """fast: with the fast deuterium of the beams, where the database has its pressure"""
        _, path, at, self.b0, charge = next(x for x in profile_database.DISCHARGES if x[0] == label)
        d = profile_database.Discharge(pathlib.Path(folder) / path.rsplit("/", 1)[1], at)
        rho = np.linspace(0, 1, 51)
        zero = np.zeros(51)
        get = lambda name, factor=1.0: d(name, rho, zero)[:, None] * factor
        te, ti, ne = (d(x if x in d.signals else "TE", rho) for x in ("TE", "TI", "NE"))
        zeff = np.full(51, charge or np.mean(d("ZEFFR", rho)[rho < profile_database.EDGE]))
        carbon = ne * (zeff - 1) / 30
        rotation = next((get(x) for x in ("VROT", "VROTM", "VROTXP") if x in d.signals), get("none"))
        self.data = {"rmin": get("RMINOR"), "rmaj": get("RMAJOR"), "kappa": get("KAPPAR"), "delta": get("DELTAR"),
                     "te": te[:, None] / 1e3, "ne": ne[:, None] / 1e19, "w0": rotation, "z_eff": zeff[:, None],
                     "ni": np.column_stack([ne - 6 * carbon, carbon]) / 1e19, "ti": np.column_stack([ti, ti]) / 1e3}
        self.charge, self.mass, self.fast = [1.0, 6.0], [2.0, 12.0], [False, False]
        rows = profile_database.fast_ions(d, zeff[0], rho) if fast else None
        if fast and rows is None:
            raise KeyError("pressure of the fast ions")
        if fast:
            n, parallel, perpendicular = rows
            n = np.maximum(n, 1e-6 * ne)
            self.data["ni"] = np.column_stack([ne - 6 * carbon - n, carbon, n]) / 1e19
            self.data["ti"] = np.column_stack([ti, ti, (parallel + 2 * perpendicular) / (3 * n * E)]) / 1e3
            self.charge, self.mass, self.fast = [1.0, 6.0, 1.0], [2.0, 12.0, 2.0], [False, False, True]
        self.r = self("rmin")
        self.a = self.r[-1]
        x, _, _ = d.signals["VOLUME"]
        x = x[x > 0.1]
        self.fit = np.polynomial.Polynomial.fit(x, d("VOLUME", x) / x**2, 4)
        self.v = rho**2 * self.fit(rho)
        slope = 2 * rho * self.fit(rho) + rho**2 * self.fit.deriv()(rho)
        if "Q" in d.signals:
            q = d("Q", rho)
        else:
            current = np.cumsum(d("CURTOT", rho) * slope) * rho[1] / (2 * np.pi * self("rmaj")[-1])
            q = self.b0 * slope**2 * d("GRHO2", rho) / np.maximum(
                8 * np.pi**3 * self("rmaj")[-1] ** 3 * MU0 * current, 1e-30)
            q[0] = q[1]
        self.data["q"] = q[:, None]
        heat = {side: sum(d(name + side, rho, zero) for name in ("QNBI", "QICRH", "QFUS")) - d(f"DW{side}R", rho, zero)
                for side in "EI"}
        self.density = [heat["E"] + d("QOHM", rho, zero) - d("QRAD", rho, zero), heat["I"]]

    def surface(self, r):
        # B_unit = dPhi/dr/(2 pi r), with the toroidal flux Phi of a field like 1/R
        self.data["polflux"] = self("rmin")[:, None]
        shape, _ = super().surface(r)
        _, slope = self.local(self.v / (2 * np.pi * self("rmaj")), r)
        return shape, self.b0 * slope / self.a / (2 * np.pi * r * self.a)

    def volume(self):
        return self.v

    def exchange(self):
        """Heat from the electrons to all ions at the temperatures of the object [W/m^3]."""
        te, ti, ne = self("te") * 1e3, self("ti") * 1e3, self("ne") * 1e19
        log = 24 - np.log(np.sqrt(ne * 1e-6) / te)
        tau = 3 * np.sqrt(ME) * (te * E) ** 1.5 * (4 * np.pi * EPS0) ** 2 / (4 * math.sqrt(2 * np.pi) * ne * log * E**4)
        ions = (self.data["ni"][:, :2] * [1, 36 / 6]).sum(1) * 1e19
        return 3 * ME / MD * ions / tau * (te - ti) * E

    def power(self):
        q = self.exchange()
        return [np.concatenate([[0], np.cumsum((p[1:] + p[:-1]) / 2 * np.diff(self.v))])
                for p in (self.density[0] - q, self.density[1] + q)]


def discharges(gacode, database):
    for name in DISCHARGES:
        yield name, Discharge(gacode, name)
    for label, *_ in profile_database.DISCHARGES:
        yield "-".join(label.replace("-", "").split()[:2]), Archived(database, label)


def local_plasma(d, r, magnetic, flow, up_e=1, up_i=1):
    """Surface and species of fast_ion_cases.f90 at r/a."""
    shape, _ = d.surface(r)
    te, ne, cs, _, field = d.units(r)
    turn = d.local(d("w0"), r)[1]  # a domega/dr
    log = 23.5 - math.log(math.sqrt(ne * 1e-6) * (te / E) ** -1.25) - math.sqrt(1e-5 + (math.log(te / E) - 2) ** 2 / 16)
    nu = 4 * math.pi * ne * E**4 * log / ((4 * math.pi * EPS0) ** 2 * (2 * te) ** 1.5 * math.sqrt(ME)) * d.a / cs
    ions = []
    for i, (z, m, fast) in enumerate(zip(d.charge, d.mass, d.fast)):
        n, dn = d.local(d("ni", i), r)
        t, dt = d.local(d("ti", i), r)
        if n * 1e19 * z / ne < 0.005:
            continue
        ions.append(dict(charge=z, density=n * 1e19 / ne, temperature=t * 1e3 * E / te, mass=m / 2, fprim=-dn / n,
                         tprim=-dt / t * (1 if fast else up_i), fast="T" if fast else "F",
                         sheared=0 if fast else -flow * shape["major"] * d.a * turn / cs))
    # Quasineutrality of value and gradient through the main ions
    main, others = ions[0], ions[1:]
    n, dn = d.local(d("ne"), r)
    main["density"] = (1 - sum(s["charge"] * s["density"] for s in others)) / main["charge"]
    main["fprim"] = (-dn / n - sum(s["charge"] * s["density"] * s["fprim"] for s in others)) \
        / (main["charge"] * main["density"])
    t, dt = d.local(d("te"), r)
    electrons = dict(charge=-1, density=1, temperature=1, mass=ME / MD, fprim=-dn / n, tprim=-dt / t * up_e, fast="F",
                     nu=nu, zeff=d.local(d("z_eff"), r)[0], sheared=main["sheared"])
    return dict(beta=magnetic * 2 * MU0 * ne * te / field**2, **shape), [main, electrons, *others]


def deck(gacode, database):
    for name, d in discharges(gacode, database):
        for r in RADII:
            for variant, change in VARIANTS.items():
                surface, species = local_plasma(d, r, *change)
                print(f"&surface name='{name} {r} {variant}' species={len(species)} transport=T scales=T turns=3 points=75 "
                      + " ".join(f"{k}={v}" for k, v in surface.items()) + " /")
                for s in species:
                    print("&ion " + " ".join(f"{k}={v}" for k, v in s.items()) + " /")


def compare(gacode, database, milca, *others):
    """Ratio of the fluxes of every model to the power balance."""
    models = {}
    for path in (milca, *others):
        rows = [row.strip().split(",") for row in open(path) if not row.startswith("case")]
        models[pathlib.Path(path).stem] = {x[0]: [float(y) for y in x[1:] if y] for x in rows}
    for variant in VARIANTS:
        pooled = {m: [] for m in models}
        for name, d in discharges(gacode, database):
            for r in RADII:
                key = f"{name} {r} {variant}"
                if not any(key in found for found in models.values()):
                    continue
                balance = d.balance(r)
                text = f"{key:36} balance {balance[0]:8.3f} {balance[1]:8.3f}"
                shape, _ = d.surface(r)
                for model, found in models.items():
                    if key not in found:
                        continue
                    row, n = found[key], sum(not f for f in d.fast)
                    if model == pathlib.Path(milca).stem:
                        # (P16), electrons with their scale behind the ions of the same count in the row
                        *fluxes, small, gamma = row
                        shearing = abs(r / shape["q"] * d.local(d("w0"), r)[1]) * d.a / d.units(r)[2]
                        reduction = 0.71 * shape["kappa"] / 1.5 * (shape["major"] / 3) ** -0.6
                        left = max(0.0, 1 - reduction * shearing / gamma) if VARIANTS[variant][1] and gamma > 0 else 1.0
                        heat = [left * x for x in fluxes[1::2]]
                        electrons = heat[1] + small
                    else:
                        heat = row[1 : 2 * (len(row) // 3) : 2]
                        electrons = heat[1]
                    ions = heat[0] + sum(heat[2 : 2 + n - 1])
                    text += f" | {electrons:8.3f} {ions:8.3f}"
                    # Surfaces without a flux count: leaving them out would hide that a model finds them stable
                    if min(balance) > 0:
                        pooled[model].append((name, electrons / balance[0], ions / balance[1]))
                print(text)
        for model, rows in pooled.items():
            for name in dict.fromkeys(x[0] for x in rows):
                one = [x[1:] for x in rows if x[0] == name]
                print(f"{variant:14} {model:14} {name:14} median over balance, electrons and ions: "
                      + " ".join(f"{np.median([x[i] for x in one]):.2f}" for i in (0, 1)))
        first, *rest = pooled
        for model in rest:
            shared(variant, model, [(a[1:], b[1:]) for a, b in zip(pooled[first], pooled[model]) if a[0] == b[0]]
                   if len(pooled[first]) == len(pooled[model]) else [])


def shared(variant, model, pairs):
    """How much of the deviation from the power balance a second model has as well."""
    for i, side in enumerate(("electrons", "ions")):
        x = np.log([(a[i], b[i]) for a, b in pairs if min(a[i], b[i]) > 0.05])
        if len(x) > 2:
            rms = lambda y: np.sqrt(np.mean(y**2))
            print(f"{variant:14} {model:14} {side:9} {len(x)} surfaces, rms logarithm over balance, first model and this one: "
                  f"{rms(x[:, 0]):.2f} {rms(x[:, 1]):.2f}, between them {rms(x[:, 0] - x[:, 1]):.2f}, correlation {np.corrcoef(x.T)[0, 1]:.2f}")


if __name__ == "__main__":
    {"decks": deck, "compare": compare}[sys.argv[1]](*sys.argv[2:])
