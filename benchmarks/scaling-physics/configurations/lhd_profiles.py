"""Measured profiles of LHD at three positions of the axis against the profile solver, and the causes of their difference.

Usage: lhd_profiles.py PROFILE_TRANSPORT EQUILIBRIA PROFILES.csv WORK [modes]. EQUILIBRIA: wout files of lhd_axis.py. PROFILES:
axis, rho, n [1e19 m^-3], T_e, T_i [keV] of Tanaka et al., IAEA FEC 2020, Fig. 5, in the data repository (README.md). Turbulence by
averages along field lines, or with `modes` the inputs for linear gyrokinetic modes, which take 10 min each on 48 cores. ln tau between two positions is the sum
of the changes by every cause, each averaged over all orders in which the causes can be switched (Shapley values).
"""
import csv
import itertools
import math
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import netCDF4
import numpy as np

program, equilibria, source, work = (Path(p).resolve() for p in sys.argv[1:5])
modes = len(sys.argv) > 5
AXES = ("3.60", "3.75", "3.90")
# The same paper: power absorbed by the electrons [MW] and its radius, effective ripple at RHO in Fig. 4b. Width of the heating: assumed
HEATING, WIDTH, FIELD = {"3.60": (3.4, 0.4), "3.75": (3.2, 0.4), "3.90": (2.9, 0.5)}, 0.12, 2.5
RHO = np.array([0.316, 0.55, 0.705, 0.835, 0.945])
RIPPLE = {"3.60": (0.014, 0.031, 0.047, 0.055, 0.052), "3.75": (0.019, 0.062, 0.110, 0.162, 0.220),
          "3.90": (0.053, 0.125, 0.205, 0.300, 0.405)}
GRID = np.linspace(0.01, 1, 100)


def integral(y, x):
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2)


def scaled(axis):
    """Equilibrium with FIELD on the axis, averaged over the angle. Returns its volume."""
    path = work / f"wout_{axis}.nc"
    path.write_bytes((equilibria / path.name).read_bytes())
    with netCDF4.Dataset(path, "a") as d:
        on = d["xm_nyq"][:] == 0
        angle = np.linspace(0, 2 * np.pi, 160, endpoint=False)
        b = np.mean([(1.5 * d["bmnc"][1, on] - 0.5 * d["bmnc"][2, on]) @ np.cos(d["xn_nyq"][on] * z) for z in angle])
        for name, v in d.variables.items():
            # The vacuum field has no pressure, so that all of it scales
            if (name.startswith(("phi", "chi", "curr", "bmn", "bsub", "bsup", "bvco", "buco", "rbtor"))
                    or name in ("b0", "volavgB", "ctor")) and v.dtype.kind == "f":
                v[...] = v[...] * FIELD / b
        return float(d["volume_p"][...])


work.mkdir(parents=True, exist_ok=True)
rows = [[r["axis"], *(float(r[k]) for k in ("rho", "n", "te", "ti"))] for r in csv.DictReader(open(source))]
measured = {a: np.array([r[1:] for r in rows if r[0] == a]).T for a in AXES}
volume = {a: scaled(a) for a in AXES}
density = {a: np.interp(GRID, measured[a][0], measured[a][1]) for a in AXES}
mean = {a: integral(density[a], GRID) / (GRID[-1] - GRID[0]) for a in AXES}
powers = np.stack([RHO**2, RHO**4, RHO**6], 1)
# eps^(3/2) as polynomial, least squares of the relative deviation
shape = {a: np.linalg.lstsq(powers / (np.array(RIPPLE[a]) ** 1.5)[:, None], np.ones(5), rcond=None)[0] for a in AXES}
edge = {a: [1e3 * np.interp(0.9, measured[a][0], measured[a][k]) for k in (2, 3)] for a in AXES}
density["parabola"], mean["parabola"] = 1.1 - 0.3 * GRID**2, 1.0
number = itertools.count()
# The law of the ions was fitted to runs with -a dln n/dr above -0.5, that of the electrons above 0.1, and the density of the experiment
# rises outwards. The second and third law leave out the density gradient of the ions and the electron scale
LAWS = {"field lines": "", "no density term": "model%line_density = 0", "nor electron scale": "model%line_density = 0, model%line_electron = 0"}
CAUSES = ("field line", "ripple", "shape of n", "level of n", "heating", "T at 0.9")


def calculated(line, ripple, form, level, heat, border, outer=0.9, stiffness=1.0, name=None, central=0, law="field lines"):
    """ln tau and the profiles rho, T_e, T_i, n. border: axis of the temperatures at 0.9, unused for outer = 1 with 100 eV there.
    central: power [MW] of a central heating of electrons and ions, half each, instead. level: axis or mean n [1e19 m^-3]. form: axis
    or `parabola`."""
    name = name or f"case-{next(number)}"
    power, centre = HEATING[heat]
    h = np.exp(-(((GRID - centre) / WIDTH) ** 2))
    if central:
        h, power = np.exp(-((GRID / 0.5) ** 2)), central / 2
    ions = 1 if central else 0
    h *= power * 1e6 / integral(h * 2 * GRID * volume[line], GRID)
    zero = 0 * GRID
    np.savetxt(work / f"{name}.txt", np.stack([GRID, 2 * GRID * volume[line], zero + 4, 0.58 * GRID, zero + 2, density[form] / mean[form]
               * mean.get(level, level) * 1e19, h, ions * h, zero, zero], 1), "%.8e")
    t = edge[border] if outer < 1 else (100, 100)
    (work / f"{name}.nml").write_text(f"""&profiles
  equilibrium = 'wout_{line}.nc', table = '{name}.txt', edge = {outer}, cells = 60, centre = 3000
  edge_te = {t[0]}, edge_ti = {t[1]}, line_turbulence = {'F' if modes else 'T'}, mode_radii = {4 if modes else 0}, mode_tolerance = 0.02
  model%mass = 1, model%harmonic = 0.7, model%line_stiffness = {stiffness}
  {LAWS.get(law, '')}
  model%ripple = 0.01, ripple_shape = 0, {', '.join(f'{100 * c:.8f}' for c in shape[ripple])} /
""")
    result = work / f"{name}.out"
    if not modes:
        result.write_text(subprocess.run([program, f"{name}.nml"], cwd=work, capture_output=True, text=True, check=True).stdout)
    text = result.read_text() if result.exists() else ""
    found = re.search(r"tau_thermal\s+(\S+)", text)
    table = [w for w in (s.split() for s in text.splitlines()) if len(w) == 10 and re.fullmatch(r"[01]\.\d{4}", w[0])]
    return (math.log(float(found.group(1))) if found else math.nan), np.array(table, float).reshape(-1, 10).T[:4]


def energy(rho, n, te, ti):
    """ln of the integral of n (T_e + T_i) rho, from 0.05 to 0.9, units 1e19 m^-3 and keV."""
    g = np.linspace(0.05, 0.9, 171)
    return math.log(integral(np.interp(g, rho, n) * (np.interp(g, rho, te) + np.interp(g, rho, ti)) * g, g))


print("| turbulence | axis, m | measured ln tau | calculated, T at 0.9 measured | 100 eV at 1 | energy inside 0.9, ln(calculated/measured) | "
      "T_e, T_i [keV] at 0.3, 0.5, 0.7 measured | calculated | T_e, T_i at 0.9, 100 eV at 1 | measured |")
for law in ("modes",) if modes else LAWS:
    start = None
    for a in AXES:
        inside, p = calculated(*[a] * 6, name=f"inside-{a}", law=law)
        whole, q = calculated(*[a] * 6, outer=1.0, name=f"whole-{a}", law=law)
        if modes and (not p.size or not q.size):
            print(f"run inside-{a}.nml and whole-{a}.nml in WORK, output to inside-{a}.out and whole-{a}.out")
            continue
        now = (energy(*measured[a]) - math.log(HEATING[a][0]), inside, whole)
        start = start or now
        at = [" ".join(f"{np.interp(x, r, t):.2f}" for t in two for x in (0.3, 0.5, 0.7)) for r, two in
              ((measured[a][0], measured[a][2:]), (p[0], p[1:3] / 1e3))]
        print(f"| {law} | {a} | " + " | ".join(f"{x - y:.2f}" for x, y in zip(now, start))
              + f" | {energy(p[0], p[3] / 1e19, *p[1:3] / 1e3) - energy(*measured[a]):.2f} | {at[0]} | {at[1]} | "
              + " ".join(f"{np.interp(0.9, q[0], t) / 1e3:.2f}" for t in q[1:3]) + " | " + " ".join(f"{t / 1e3:.2f}" for t in edge[a]) + " |")
if modes:
    sys.exit()
print("\nn averaged over the radius [1e19 m^-3]: " + ", ".join(f"{mean[a]:.2f}" for a in AXES))
for a in AXES[1:]:
    print(f"ISS04 for this density and power, {a}: {0.54 * math.log(mean[a] / mean['3.60']) - 0.61 * math.log(HEATING[a][0] / HEATING['3.60'][0]):.3f}")
print("\n| turbulence | axis, m | outer boundary | all | " + " | ".join(CAUSES) + " | all, turbulence halved, doubled |")
with ThreadPoolExecutor(8) as pool:
    for law, outer, a in itertools.product(LAWS, (0.9, 1.0), AXES[1:]):
        causes = CAUSES if outer < 1 else CAUSES[:-1]
        count = len(causes)

        def case(switch, stiffness=1.0):
            picked = [a if on else "3.60" for on in switch] + ["3.60"] * (6 - count)
            return calculated(*picked, outer=outer, stiffness=stiffness, law=law)[0]
        corners = list(itertools.product((0, 1), repeat=count))
        value = dict(zip(corners, pool.map(case, corners)))
        parts = []
        for k in range(count):
            total = 0.0
            for c in corners:
                if not c[k]:
                    m = sum(c)
                    weight = math.factorial(m) * math.factorial(count - 1 - m) / math.factorial(count)
                    total += weight * (value[c[:k] + (1,) + c[k + 1:]] - value[c])
            parts.append(f"{total:.2f}")
        parts += [""] * (6 - count)
        first, last = corners[0], corners[-1]
        other = ", ".join(f"{case(last, x) - case(first, x):.2f}" for x in (0.5, 2.0))
        print(f"| {law} | {a} | {'T measured at 0.9' if outer < 1 else '100 eV at 1'} | {value[last] - value[first]:.2f} | "
              + " | ".join(parts) + f" | {other} |")

# Settings of the comparison with the database in factor.py, 100 eV at 1
print("\n| turbulence | mean n, central power | density profile | " + " | ".join(f"ln tau at {a} m" for a in AXES) + " |")
for law, (level, power), form in itertools.product(LAWS, ((3.0, 5.0), (1.5, 2.0)), ("parabola", "measured")):
    tau = [calculated(a, a, a if form == "measured" else form, level, a, a, outer=1.0, central=power, law=law)[0] for a in AXES]
    print(f"| {law} | {level}e19, {power} MW | {form} | " + " | ".join(f"{t - tau[0]:.2f}" for t in tau) + " |")
