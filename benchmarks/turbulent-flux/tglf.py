"""The plasmas of MILCA as input of TGLF, and its fluxes in the format of MILCA.

usage: tglf.py decks FILE.nml DIRECTORY SAT_RULE      input of fast_ion_cases, see channel_fluxes.py
       tglf.py cgyro cgyro.csv DIRECTORY SAT_RULE     the nonlinear runs of CGYRO
       tglf.py collect DIRECTORY > FILE.csv           case, particles and heat of each species, heat at k_y rho_s > 1
       tglf.py judge cgyro.csv FILE.csv               TGLF over CGYRO

TGLF: https://github.com/gafusion/gacode, run with `tglf -e CASE -p DIRECTORY`. Fluxes over n_e T_e c_s (rho_s/a)^2
with rho_s in B_unit. The species keep their order, but for the electrons, which TGLF wants first.
"""
import csv
import json
import math
import pathlib
import re
import sys


def groups(path):
    """Surfaces with their species from the namelist."""
    for line in open(path):
        name = re.search(r"name='([^']*)'", line)
        values = {}
        for key, value in re.findall(r"(\w+)=([^\s/']+)", line):
            values[key] = value if value in "TF" else float(value)
        if line.startswith("&surface"):
            surface, species = dict(values, name=name[1]), []
        else:
            species.append(values)
            if len(species) == surface["species"]:
                yield surface, species


def write(root, name, s, species, rule):
    get = lambda x, key, default=0.0: x.get(key, default)
    order = sorted(range(len(species)), key=lambda i: species[i]["charge"] > 0)
    electrons = species[order[0]]
    r, q, beta = s["r"], s["q"], get(s, "beta")
    pressure = sum(x["density"] * x["temperature"] * (x["fprim"] + x["tprim"]) for x in species)
    out = {"UNITS": "CGYRO", "SAT_RULE": rule, "KYGRID_MODEL": 4, "NKY": 19, "NMODES": len(species) + 2,
           "NBASIS_MAX": 6, "GEOMETRY_FLAG": 1, "USE_BPER": ".true." if beta > 0 else ".false.", "NS": len(species),
           "BETAE": beta, "XNUE": get(electrons, "nu"), "ZEFF": get(electrons, "zeff", 1.0),
           "RMIN_LOC": r, "RMAJ_LOC": s["major"], "DRMAJDX_LOC": get(s, "shift"), "KAPPA_LOC": get(s, "kappa", 1.0),
           "S_KAPPA_LOC": get(s, "s_kappa"), "DELTA_LOC": get(s, "delta"), "S_DELTA_LOC": get(s, "s_delta"),
           "Q_LOC": q, "Q_PRIME_LOC": q**2 * s["shear"] / r**2,
           "P_PRIME_LOC": -q / r * beta / (8 * math.pi) * pressure,
           "VEXB_SHEAR": get(electrons, "sheared") * r / (q * s["major"])}
    for i, k in enumerate(order, 1):
        x = species[k]
        out |= {f"ZS_{i}": x["charge"], f"MASS_{i}": x["mass"], f"AS_{i}": x["density"], f"TAUS_{i}": x["temperature"],
                f"RLNS_{i}": x["fprim"], f"RLTS_{i}": x["tprim"], f"VPAR_SHEAR_{i}": get(x, "sheared")}
    path = pathlib.Path(root) / re.sub(r"[^\w.+-]", "_", name)
    path.mkdir(parents=True, exist_ok=True)
    (path / "input.tglf").write_text("".join(f"{k}={v}\n" for k, v in out.items()))
    (path / "case.json").write_text(json.dumps({"name": name, "order": order}))


def runs(path):
    """The nonlinear runs of CGYRO, as local plasmas."""
    for x in csv.DictReader(open(path)):
        v = {k: float(y) for k, y in x.items() if k != "case"}
        yield dict(v, name=x["case"]), [
            dict(charge=1.0, density=1.0, temperature=v["t_i"], mass=v["m_i"], fprim=v["fprim"], tprim=v["tprim_i"]),
            dict(charge=-1.0, density=1.0, temperature=1.0, mass=v["m_e"], fprim=v["fprim"], tprim=v["tprim_e"],
                 nu=v["nu"])], v


def collect(root):
    print("case,particles and heat of each species,heat of each species at k_y rho_s > 1")
    for path in sorted(pathlib.Path(root).glob("*/case.json")):
        case = json.loads(path.read_text())
        order = case["order"]
        n = len(order)
        flux = [float(x) for x in (path.parent / "out.tglf.gbflux").read_text().split()]
        ky = [float(x) for x in (path.parent / "out.tglf.ky_spectrum").read_text().splitlines()[2:]]
        small, species = [0.0] * n, -1
        for line in open(path.parent / "out.tglf.sum_flux_spectrum"):
            if "species" in line:
                # Species after species, with magnetic fluctuations their part follows as a further field
                species, row = int(re.search(r"species\s*=\s*(\d+)", line)[1]) - 1, 0
            elif re.match(r"\s*-?\d", line):
                small[species] += float(line.split()[1]) * (ky[row] > 1)
                row += 1
        back = [order.index(k) for k in range(n)]
        print(case["name"], *(f"{flux[i]:.5g},{flux[n + i]:.5g}" for i in back), *(f"{small[i]:.5g}" for i in back), sep=",")


def judge(path, found):
    found = {x[0]: [float(y) for y in x[1:]] for x in csv.reader(open(found)) if x[0] != "case"}
    logs = []
    for s, _, v in runs(path):
        f = found[s["name"]]
        logs.append((math.log(f[1] / v["heat_i"]), math.log(f[3] / v["heat_e"])))
    for i, name in enumerate(("ions", "electrons")):
        x = sorted(l[i] for l in logs)
        print(f"{name}: median {math.exp(x[len(x) // 2]):.2f}, rms factor "
              f"{math.exp(math.sqrt(sum(y * y for y in x) / len(x))):.2f} of {len(x)} runs")


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "collect":
        collect(*args)
    elif mode == "judge":
        judge(*args)
    else:
        for surface, species, *_ in groups(args[0]) if mode == "decks" else runs(args[0]):
            write(args[1], surface["name"], surface, species, int(args[2]))
