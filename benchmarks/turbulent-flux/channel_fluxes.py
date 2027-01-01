"""Heat fluxes of (I8) at the measured gradients of DIII-D discharges against the power balance.

usage: channel_fluxes.py decks GACODE > FILE.nml                 input of benchmark_fast_ions
       channel_fluxes.py compare GACODE channel_fluxes.csv        needs numpy, like decks

GACODE: checkout of https://github.com/gafusion/gacode, whose profiles_gen/sample_data holds the profiles and
the power densities. No coefficient was fitted to these discharges. Units: fluxes over
n_e T_e c_s (rho_s/a)^2, c_s = (T_e/m_D)^(1/2), rho_s in B_unit = q/r dpsi/dr, a the half width of the last surface.
"""
import math
import pathlib
import sys

import numpy as np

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



def deck(root):
    for name in DISCHARGES:
        d = Discharge(root, name)
        for r in RADII:
            shape, _ = d.surface(r)
            te, ne, cs, _, field = d.units(r)
            turn = d.local(d("w0"), r)[1]  # a domega/dr
            log = 23.5 - math.log(math.sqrt(ne * 1e-6) * (te / E) ** -1.25) - math.sqrt(1e-5 + (math.log(te / E) - 2) ** 2 / 16)
            nu = 4 * math.pi * ne * E**4 * log / ((4 * math.pi * EPS0) ** 2 * (2 * te) ** 1.5 * math.sqrt(ME)) * d.a / cs
            for variant, (magnetic, flow, up_e, up_i) in VARIANTS.items():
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
                beta = magnetic * 2 * MU0 * ne * te / field**2
                species = [main, electrons, *others]
                print(f"&surface name='{name} {r} {variant}' species={len(species)} transport=T scales=T turns=3 points=75 "
                      f"beta={beta} " + " ".join(f"{k}={v}" for k, v in shape.items()) + " /")
                for s in species:
                    print("&ion " + " ".join(f"{k}={v}" for k, v in s.items()) + " /")


def compare(root, path):
    found = {}
    for row in open(path):
        x = row.strip().split(",")
        if x[0].split()[0] in DISCHARGES:
            found[x[0]] = [float(y) for y in x[1:] if y]
    for name in DISCHARGES:
        d = Discharge(root, name)
        print(f"\n{name}: r/a, electrons: balance, ion scale, electron scale; ions: balance, rule; share left by gamma_E")
        for variant in VARIANTS:
            logs = []
            for r in RADII:
                row = found.get(f"{name} {r} {variant}")
                if row is None:
                    continue
                *fluxes, small, gamma = row
                heat = fluxes[1::2]
                shape, _ = d.surface(r)
                turn, cs = d.local(d("w0"), r)[1], d.units(r)[2]
                shearing = abs(r / shape["q"] * turn) * d.a / cs
                left = max(0.0, 1 - shearing / gamma) if VARIANTS[variant][1] and gamma > 0 else 1.0
                thermal = [h for h, f in zip([heat[0], *heat[2:]], [False] * (len(heat) - 1 - any(d.fast)) + [True] * any(d.fast))
                           if not f]
                qe, qi = d.balance(r)
                print(f"{variant:14} {r} {qe:8.2f} {left * heat[1]:8.2f} {small:8.2f}   {qi:8.2f} {left * sum(thermal):8.2f}   {left:.2f}")
                if left * heat[1] + small > 0 and left * sum(thermal) > 0 and qe > 0 and qi > 0:
                    logs.append((math.log((left * heat[1] + small) / qe), math.log(left * sum(thermal) / qi)))
            if logs:
                print(f"{variant:14} median ratio", *(f"{math.exp(np.median([x[i] for x in logs])):.2f}" for i in (0, 1)),
                      "rms factor", *(f"{math.exp(math.sqrt(np.mean([x[i]**2 for x in logs]))):.2f}" for i in (0, 1)))


if __name__ == "__main__":
    if sys.argv[1] == "decks":
        deck(sys.argv[2])
    else:
        compare(sys.argv[2], sys.argv[3])
