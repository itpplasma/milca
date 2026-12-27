"""neutral_beam against BEAMS3D, shine-through on JT-60U and W7-X and driven current on JT-60U.

python -I compare.py BUILD WORK, with BUILD the directory of neutral_beam and nested_equilibrium.
The VMEC files and references of STELLOPT (MIT) are downloaded into WORK.
"""
import csv
import json
import math
import pathlib
import re
import statistics
import subprocess
import sys
import urllib.request

COMMIT = "2acfe9e914216960a315466b7458997e15c1b81b"
SOURCE = f"https://raw.githubusercontent.com/PrincetonUniversity/STELLOPT/{COMMIT}/BENCHMARKS/"
FILES = {
    "wout_ORBITS_depo.nc": "BEAMS3D_TEST/wout_ORBITS_depo.nc",
    "BENCH_DATA.json": "BEAMS3D_TEST/BENCH_DATA.json",
    "wout_w7x.nc": "DIAGNO_TEST/wout_w7x.nc",
}
HERE = pathlib.Path(__file__).resolve().parent
build, work = (pathlib.Path(a).resolve() for a in sys.argv[1:3])


def fetch():
    work.mkdir(parents=True, exist_ok=True)
    for name, path in FILES.items():
        if not (work / name).exists():
            urllib.request.urlretrieve(SOURCE + path, work / name)


def text(value):
    if isinstance(value, str):
        return f"'{value}'"
    if isinstance(value, (list, tuple)):
        return ", ".join(repr(float(v)) for v in value)
    return repr(value)


def run(**entries):
    """Totals as (value, numerical, input, model), profile rows and the mean pitch"""
    lines = "\n".join(f"  {k} = {text(v)}" for k, v in entries.items())
    (work / "case.nml").write_text(f"&injection\n{lines}\n/\n")
    done = subprocess.run([build / "neutral_beam", "case.nml"], cwd=work, capture_output=True,
                          text=True, check=True).stdout
    totals, rows = {}, []
    for line in done.splitlines():
        found = re.match(r"([a-z][a-z -]{14})(?:of 1|MW|1e20|MJ|kA|N m)\s+(.*)", line)
        if found:
            totals[found[1].strip()] = [float(x) for x in found[2].split()]
        elif re.match(r"\s+\d", line):
            rows.append([float(x) for x in line.split()])
    pitch = float(re.search(r"trapped orbits\s+(\S+)", done)[1])
    return totals, rows, pitch


def aim(start, target):
    """Launcher and angles of a line between two Cartesian points"""
    d = [b - a for a, b in zip(start, target)]
    length = math.hypot(*d)
    d = [x / length for x in d]
    phi = math.atan2(start[1], start[0])
    radial = d[0] * math.cos(phi) + d[1] * math.sin(phi)
    along = d[1] * math.cos(phi) - d[0] * math.sin(phi)
    return {"launcher": [math.hypot(*start[:2]), math.degrees(phi), start[2]],
            "toroidal_angle": math.degrees(math.atan2(along, -radial)),
            "poloidal_angle": math.degrees(math.asin(d[2]))}


def beams3d():
    print("BEAMS3D: shine-through [%], ratio of the births in rho > 0.1 (median, scatter)")
    reference = json.loads((work / "BENCH_DATA.json").read_text())["ORBITS_depo"]
    rho = [i / 100 for i in range(101)]
    start = [11.6619 * math.cos(0.5404), -11.6619 * math.sin(0.5404), 0.0]
    paths = [aim([12.0, 0.0, 0.0], [11.0, 0.0, 0.0]), aim(start, [10.0, 0.0, 0.0])]
    names = {0: "Deposition_B1E1", 1: "Deposition_B1E2", 3: "Deposition_B2E1", 4: "Deposition_B2E2"}
    for i in range(6):
        totals, rows, _ = run(
            equilibrium="wout_ORBITS_depo.nc", energy=[60.0, 30.0, 20.0][i % 3], mass=1.0073,
            ion_mass=1.0, zeff=1.0, density=[2.0e19 * (1.2 - r * r) for r in rho],
            temperature=[3000 * (1 - r * r) for r in rho], radius=0.1, rings=6, spokes=12,
            shells=16, points=400, **paths[i // 3])
        shine = 100 * totals["shine-through"][0]
        line = f"{'radial' if i < 3 else 'tangential':11}{[60, 30, 20][i % 3]} keV"
        line += f"{shine:9.4f}{reference['Shinethrough'][i]:9.4f}"
        if i in names:
            ratio = [r[1] / b for r, b in zip(rows[2:-1], reference[names[i]][2:-1])]
            line += f"{statistics.median(ratio):8.3f}{statistics.stdev(ratio):7.3f}"
        print(line)


def published(name):
    with open(HERE / "published" / name / "points.csv") as file:
        return [(r["curve"], float(r["x"]), float(r["y"])) for r in csv.DictReader(file)]


def jt60u_equilibrium():
    """Major radius 3.3 m as in the efficiencies of the paper. Minor radius and elongation are
    assumed."""
    config = """&nested_input
  nfp = 1, mpol = 1, ntor = 0, phiedge = 13.0, rbc(0,0) = 3.3, rbc(0,1) = 0.9, zbs(0,1) = 1.2
  iota = 0.7, -0.45, pressure = 2.0e4, -2.0e4, radial_elements = 8, map_mpol = 8
  tolerance = 1e-9, wout_file = 'wout_jt60u.nc'
/
"""
    (work / "jt60u.nml").write_text(config)
    subprocess.run([build / "nested_equilibrium", "--config", "jt60u.nml"], cwd=work, check=True,
                   stdout=subprocess.DEVNULL)


def tangent(radius, major=3.3, start=6.0):
    """Horizontal line in the midplane tangent to radius"""
    return {"launcher": [start, 0.0, 0.0],
            "toroidal_angle": math.degrees(math.asin(radius / start))}


def shine_jt60u():
    print("JT-60U: n L [1e20/m^2], shine-through measured, calculated for Zeff 1.3 and 2.2, "
          "measured over calculated for 1.75")
    lever = 2.6
    length = 2 * math.sqrt(4.2**2 - lever**2)
    ratios, slopes = [], []
    for _, line, shine in published("jt-60u"):
        value = [run(equilibrium="wout_jt60u.nc", energy=350.0, mass=1.0, ion_mass=1.0, zeff=z,
                     density=[line / length * 1e20] * 2, temperature=[3000.0, 3000.0],
                     **tangent(lever))[0]["shine-through"][0] for z in (1.3, 1.75, 2.2)]
        ratios.append(shine / value[1])
        slopes.append(math.log(shine) / math.log(value[1]))
        print(f"{line:8.3f}{shine:8.3f}{value[0]:8.3f}{value[2]:8.3f}{ratios[-1]:8.2f}")
    print(f"median {statistics.median(ratios):.2f}, range {min(ratios):.2f} to {max(ratios):.2f}, "
          f"cross section {statistics.median(slopes):.2f}, {min(slopes):.2f} to {max(slopes):.2f}")


def w7x_source(side):
    """Source 7 (side 1) or 8 (-1) of the injector NI21, one field period lower. Positions of the
    source, crossing and target from w7x_beam_params.m of matlabVMEC."""
    x, y = 0.34219, 6.74132
    phi = math.atan2(y, x) - math.radians(72)
    origin = [math.hypot(x, y) * math.cos(phi), math.hypot(x, y) * math.sin(phi)]
    axis = phi - math.radians(7.4441)
    u, v = (math.cos(axis), math.sin(axis)), (-math.sin(axis), math.cos(axis))
    start = [origin[i] + 6.5 * u[i] + side * 0.47 * v[i] for i in (0, 1)] + [0.905]
    end = [origin[i] - 0.5 * u[i] - side * 0.0362 * v[i] for i in (0, 1)] + [0.305]
    inside = [a + 0.8 * (b - a) for a, b in zip(start, end)]
    return aim(inside, end)


def at(points, x):
    """Linear in points, held constant beyond them"""
    if x <= points[0][0]:
        return points[0][1]
    for (a, f), (b, g) in zip(points, points[1:]):
        if x <= b:
            return f + (g - f) * (x - a) / (b - a)
    return points[-1][1]


def shine_w7x():
    print("W7-X: shine-through [%] of sources 7 and 8, mean pitch of the births, mean of both,\n"
          "      model error, calorimetry of the pulse, FIDASIM without and with plasma outside")
    cases = [("w7x-037", "20180823.037", 47.0, (32, 61, 7), 10.7, (12.2, 10.7)),
             ("w7x-016", "20181009.016 at 2.15 s", 54.0, (30, 50, 20), 6.8, (11.9, 10.8)),
             ("w7x-016", "20181009.016 at 4.85 s", 54.0, (30, 50, 20), 6.8, (6.1, 5.6))]
    for name, curve, energy, atoms, measured, code in cases:
        density, temperature = ([(x, y) for c, x, y in published(f"{name}-{kind}") if c == curve]
                                for kind in ("density", "temperature"))
        power = [a / (j + 1) for j, a in enumerate(atoms)]
        rho = [i / 50 for i in range(51)]
        shine, pitch, error = [], [], []
        for side in (1, -1):
            totals, _, mean = run(
                equilibrium="wout_w7x.nc", energy=energy, mass=1.0, ion_mass=1.0, zeff=1.5,
                shares=[p / sum(power) for p in power], radius=0.14, rings=4,
                density=[at(density, r) * 1e20 for r in rho],
                temperature=[at(temperature, r) * 1e3 for r in rho], **w7x_source(side))
            shine.append(100 * totals["shine-through"][0])
            error.append(100 * totals["shine-through"][3])
            pitch.append(abs(mean))
        print(f"{curve:24}{shine[0]:6.1f}{shine[1]:6.1f}{pitch[0]:7.2f}{pitch[1]:6.2f}"
              f"{sum(shine) / 2:7.1f}{sum(error) / 2:6.1f}{measured:7.1f}{code[0]:7.1f}{code[1]:6.1f}")


def current_jt60u():
    print("JT-60U: driven current [kA] measured, code of the paper, calculated for Zeff 2, 3 and 4,"
          "\n        lowest and highest of the assumed profiles and paths at Zeff 3")
    # Line average [1e19/m^3], T_e(0) [keV], energy [keV], power [MW], measured, code
    cases = [("1 MA", 2.3, 4.5, 330.0, 3.9, 220, 270),
             ("E036736", 0.74, 10.0, 360.0, 3.75, 1000 / 0.84, 1000 / 0.84),
             ("E036715", 3.05, 13.0, 360.0, 4.0, None, 608)]
    rho = [i / 50 for i in range(51)]
    for name, line, hot, energy, power, measured, code in cases:
        def driven(zeff, peak=1.5, lever=2.6):
            # n = n(0) (1 - rho^2)^0.5 has the line average pi/4 n(0)
            n = [line * 1e19 * 4 / math.pi * math.sqrt(max(1 - r * r, 1e-4)) for r in rho]
            t = [1e3 * hot * max(1 - r * r, 1e-3)**peak for r in rho]
            return run(equilibrium="wout_jt60u.nc", energy=energy, power=power, mass=2.0,
                       ion_mass=2.0, zeff=zeff, density=n, temperature=t, radius=0.2, focus=0.0,
                       **tangent(lever))[0]["driven current"][0]
        values = [driven(z) for z in (2.0, 3.0, 4.0)]
        spread = [driven(3.0, p, lever) for p in (1.0, 2.0) for lever in (2.3, 2.9)]
        print(f"{name:9}{measured or math.nan:7.0f}{code:7.0f}" + "".join(f"{abs(v):7.0f}" for v in
              values + [min(spread, key=abs), max(spread, key=abs)]))


fetch()
beams3d()
jt60u_equilibrium()
shine_jt60u()
shine_w7x()
current_jt60u()
