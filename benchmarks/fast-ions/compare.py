"""Tables of docs/gyrokinetics.md, "Fast ions", from the results of fast_ion_cases, CGYRO, GS2 and GENE.

usage: compare.py collect (cgyro | gs2) DIRECTORY > FILE.csv
       compare.py gene | alphas | codes | transport

collect reads the last frequencies below DIRECTORY/SET/CASE_KY, in c_s/a with omega > 0 in the direction of the ions.
The tables use the csv files in results/.
"""
import csv
import math
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).parent


def collect(code, root):
    print("set,case,ky,omega,gamma")
    for d in sorted(pathlib.Path(root).glob("*/*/")):
        case, ky = d.name.rsplit("_", 1) if "_" in d.name else (d.name, "")
        if code == "cgyro":
            # Rows of frequency and growth rate. A mode counts if the last ten agree within 0.2 % of the growth rate
            path = d / "out.cgyro.freq"
            rows = [[float(x) for x in line.split()[-2:]] for line in path.open()][-10:] if path.exists() else []
            if len(rows) < 10 or any(max(c) - min(c) > 2e-3 * abs(rows[-1][1]) for c in zip(*rows)) or rows[-1][1] <= 0:
                continue
            omega, gamma = -rows[-1][0], rows[-1][1]
        else:
            # Speeds over (2 T_e/m_D)^(1/2)
            text = subprocess.run(["ncdump", "-v", "omega_average", d / "gs2.out.nc"], capture_output=True, text=True).stdout
            last = [x for x in text.splitlines() if "," in x and not x.lstrip().startswith(":")][-1]
            omega, gamma = (float(x) * math.sqrt(2) for x in last.replace(";", "").split(",")[:2])
        print(f"{d.parent.name},{case},{ky},{omega:.5f},{gamma:.5f}")


def read(name):
    with open(HERE / "results" / name) as f:
        return list(csv.DictReader(f))


def table(name):
    """omega and gamma of fast_ion_cases by case and wave number."""
    return {(r["case"], float(r["ky"])): (float(r["omega"]), float(r["gamma"])) for r in read(name)}


def gene():
    """Growth rates over those without fast ions against figures 1 and 4, where a and the shape are not given."""
    figure = {}
    with open(HERE / "gene.csv") as f:
        for r in csv.DictReader(f):
            figure.setdefault((r["figure"], r["curve"]), []).append((r["x"] and float(r["x"]), float(r["y"])))
    variants = ("", " kappa", " aspect", " collisions")
    for panel, curve, name, suffix in (("1a", "helium", "helium", ""), ("1b", "deuterium", "deuterium", ""),
                                       ("4b", "magnetic", "helium", " magnetic")):
        ours = table(name + ".csv")
        none = figure["1b" if name == "deuterium" else "1a", "reference"][0][1]
        print(f"\n{curve}: T_f/T_e, GENE, MILCA with {[v or 'circle' for v in variants]}")
        errors = [[] for _ in variants]
        rows = [(x, y) for x, y in figure[panel, curve]]
        if not suffix:
            rows.append(("dilution", figure[panel, "dilution"][0][1]))
        for x, y in rows:
            key = "dilution" if x == "dilution" else min((k[0] for k in ours if k[0].startswith("T") and " " not in k[0]),
                                                         key=lambda k: abs(float(k[1:]) - x))
            if x != "dilution" and abs(float(key[1:]) - x) > 0.1:
                continue
            values = [ours[key + suffix + v, 0.5][1] / ours["none" + v, 0.5][1] for v in variants]
            for e, v in zip(errors, values):
                e.append(math.log(v / (y / none)))
            print(x, f"{y / none:.3f}", *(f"{v:.3f}" for v in values))
        print("rms of the logarithm", *(f"{math.sqrt(sum(a * a for a in e) / len(e)):.3f}" for e in errors),
              "largest", *(f"{max(map(abs, e)):.3f}" for e in errors))
    ours = table("gradient.csv")
    none = table("helium.csv")["none", 0.5][1]
    print("\ngradient of the helium temperature: T_f/T_e, R/L_Tf, GENE, MILCA")
    for t in ("T5.5", "T6", "T12", "T26"):
        for x, y in figure["4a", t]:
            if (f"{t} {x}", 0.5) in ours:
                print(t, x, f"{y / figure['1a', 'reference'][0][1]:.3f}", f"{ours[f'{t} {x}', 0.5][1] / none:.3f}")


def alphas():
    """Growth rate with slowing-down and Maxwellian alphas over that with the ions they leave against GS2."""
    with open(HERE / "alphas.csv") as f:
        rows = [(r["curve"], float(r["x"]), float(r["y"])) for r in csv.DictReader(f)]
    ours = table("boltzmann.csv")
    print("\nalphas/n_e, GS2, MILCA on the s-alpha line and on a circle: slowing down, Maxwellian")
    for n in (0.05, 0.1, 0.15):
        line = [n]
        for kind in ("slowing", "maxwellian"):
            near = {c: min((abs(x - n), y) for k, x, y in rows if k == c)[1] for c in (kind, "dilution")}
            line.append(f"{near[kind] / near['dilution']:.3f}")
            for where in ("", " circle"):
                line.append(f"{ours[f'{kind}-{n}{where}', 0.2121][1] / ours[f'dilution-{n}{where}', 0.2121][1]:.3f}")
        print(*line)


def codes():
    for code, long in (("cgyro", ""), ("cgyro", "-long"), ("gs2", "")):
        if not (HERE / "results" / (code + ".csv")).exists():
            continue
        print(f"\n{code}{' and 9 turns in MILCA' if long else ''}: set, case, k_y, omega and gamma of MILCA, their deviations")
        found = {}
        for r in read(code + ".csv"):
            name = r["case"]
            path = HERE / "results" / f"{r['set']}{long}.csv"
            ours = table(path.name) if path.exists() else {}
            if not r["ky"] or (name, float(r["ky"])) not in ours:
                continue
            w, g = ours[name, float(r["ky"])]
            a, b = float(r["omega"]), float(r["gamma"])
            # Two modes of nearly the same growth rate at 20 % alpha particles
            if g <= 0 or b <= 0 or code == "gs2" and name.endswith("-0.2"):
                continue
            print(r["set"], name, r["ky"], f"{w:.4f} {g:.4f} {w / a - 1:+.4f} {g / b - 1:+.4f}")
            found.setdefault(r["set"], []).append(abs(g / b - 1))
        for k, v in found.items():
            print(k, f"median {sorted(v)[len(v) // 2]:.4f} largest {max(v):.4f} of {len(v)}")


def transport():
    """Ion heat over that at T_f = 6.9 T_e against the nonlinear runs of figure 5."""
    with open(HERE / "results" / "transport.csv") as f:
        rows = [line.strip().split(",") for line in f if line.startswith(("electrostatic", "magnetic"))]
    heat = {r[0]: [float(x) for x in r[2::2]] for r in rows}
    for group in ("electrostatic", "magnetic", "magnetic q=1", "magnetic kappa"):
        base = heat[f"{group} T6.9"][0]
        print(group, "ion heat at 6.9 T_e", f"{base:.1f}", "electrons", f"{heat[f'{group} T6.9'][1]:.1f}",
              "fast", f"{heat[f'{group} T6.9'][2]:.1f}", "none", f"{heat[f'{group} none'][0]:.1f}")
        print("  ", *(f"{k.split('T')[-1]}: {v[0] / base:.3f}" for k, v in heat.items()
                      if k.rsplit(" ", 1)[0] == group and "none" not in k))


if __name__ == "__main__":
    if sys.argv[1] == "collect":
        collect(sys.argv[2], sys.argv[3])
    else:
        {"gene": gene, "alphas": alphas, "codes": codes, "transport": transport}[sys.argv[1]]()
