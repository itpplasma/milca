"""Compares the program with measured detachment. Nothing in the program is fitted to these data.

1. Nitrogen concentration of partially detached outer targets in ASDEX Upgrade and JET, Fig. 8
   of Henderson et al. (2021), 10.1016/j.nme.2021.101000. The figure gives every measurement
   beside its regression. The density follows from the regression, Eq. (6) at 6.25 MW in JET
   and Eq. (4) at 2.7 MW, 0.8 MA in ASDEX Upgrade, where only the product of both is known.
2. ASDEX Upgrade 39520, values in the text of Body et al. (2025), Sec. 7.4,
   10.1088/1741-4326/ade4d9.
3. Target temperature against concentration, Fig. 9 of Henderson et al. (2021).
4. W7-X 20180814.024, values in the text of Schmitz et al. (2021),
   10.1088/1741-4326/abb51e: 90 eV upstream and 40 eV at the target with 35 % of the power
   radiated, 40 eV and 8 to 13 eV with 75 to 80 %. Effective charge 1.5: at most 1.7 % carbon.
"""

import csv
from math import pi
from pathlib import Path
from statistics import median, quantiles

from program import run

HERE = Path(__file__).parent
SHARE = 2.37  # power over the separatrix over that to the outer divertor, Henderson, Sec. 4
# Connection length: ASDEX Upgrade from Body et al., JET pi q95 R with the same quarter in the
# divertor. Shape, field, current: Henderson et al., Table 1.
DEVICE = {
    "AUG": ({"length": 20, "length_divertor": 5},
            {"major_radius": 1.65, "minor_radius": 0.5, "elongation": 1.7, "current": 0.8e6,
             "field": 2.5, "spreading": 2e-3}),
    "JET": ({"length": 27, "length_divertor": 6.8},
            {"major_radius": 2.9, "minor_radius": 0.9, "elongation": 1.7, "current": 2.5e6,
             "field": 2.7, "spreading": 2e-3}),
}


def rows(name):
    lines = [x for x in (HERE / name).read_text().splitlines() if not x.startswith("#")]
    return list(csv.DictReader(lines))


def case(device, power, density, temperature=4.0, **more):
    line, tokamak = DEVICE[device]
    return ({**line, "density": density, "target_temperature": temperature, **more},
            {**tokamak, "power": power * SHARE * 1e6})


def summary(name, ratio):
    q = quantiles(ratio, n=20)
    print(f"{name}: {len(ratio)} points, calculated over measured: median {median(ratio):.2f}, "
          f"range {min(ratio):.2f} to {max(ratio):.2f}, 5 to 95 % {q[0]:.2f} to {q[-1]:.2f}")


def database():
    ratios = []
    for device in DEVICE:
        data = [r for r in rows("henderson_2021_figure8.csv") if r["device"] == device]
        cases = []
        for r in data:
            x = float(r["regression"])
            power = 2.7 if device == "AUG" else 6.25
            density = ((28.22 * power**1.19 * 0.8**0.69 / x) ** (1 / 2.77) if device == "AUG"
                       else (124.5 / x) ** (1 / 2.43))
            cases.append(case(device, power, density * 1e19))
        result = run(cases)
        print(f"# {device}: density 1e19/m3, upstream eV, measured %, calculated %, ratio")
        ratio = []
        for c, r, o in zip(cases, data, result):
            measured, value = float(r["measured"]), 100 * o["concentration"]
            ratio.append(value / measured)
            print(f"{c[0]['density'] / 1e19:6.2f}{o['upstream_temperature']:7.0f}{measured:7.2f}"
                  f"{value:7.2f}{ratio[-1]:7.2f}")
        summary(device, ratio)
        ratios += ratio
    summary("both", ratios)
    # Influence of what the figure does not give
    for power in (1.5, 5.0):
        density = (28.22 * power**1.19 * 0.8**0.69 / 6.8) ** (1 / 2.77)
        o, = run([case("AUG", power, density * 1e19)])
        print(f"ASDEX Upgrade, 6.8 % measured, {power} MW: ratio {o['concentration'] / 0.068:.2f}")
    for t in (3.0, 5.0):
        o, = run([case("JET", 6.25, 2.8e19, t)])
        print(f"JET, 2.8e19/m3, {t:.0f} eV: {100 * o['concentration']:.2f} %")


def discharge():
    line, tokamak = DEVICE["AUG"]
    shape = {**tokamak, "elongation": 1.6, "current": 1e6, "power": 5.5e6}
    line = {**line, "density": 3.3e19, "species": ["N", "Ar"], "share": [1.0, 0.05],
            "target_temperature": 2.0}
    names = ("width of Eich 2013, spreading 2 mm", "width 2.4 mm, spreading as in Body 2025")
    shapes = (shape, {**shape, "flux_width": 2.4e-3, "spreading": 2 * 2.4e-3 / 1.64})
    print("# ASDEX Upgrade 39520: measured nitrogen 2.0 +- 0.5 %, upstream about 100 eV")
    for name, o in zip(names, run([(line, s) for s in shapes])):
        print(f"{name}: {100 * o['concentration']:.2f} %, upstream {o['upstream_temperature']:.0f}"
              f" eV, ratio {o['concentration'] / 0.02:.2f}")


def curve():
    points = [r for r in rows("henderson_2021_figure9.csv") if r["curve"] == "marker"]
    temperature = [float(r["x"]) for r in points]
    result = run([case("AUG", 2.7, 2.8e19, t) for t in temperature])
    print("# target eV, concentration over that at 4 eV: measured, calculated")
    for t, r, o in zip(temperature, points, result):
        print(f"{t:6.1f}{float(r['y']) / float(points[0]['y']):7.2f}"
              f"{o['concentration'] / result[0]['concentration']:7.2f}")


def island():
    """Parallel heat flux P L/(4 pi^2 R a W): power P through the area of the last closed
    surface times the radial pitch W/L of the island, Feng et al. (2021): W = 7 cm, 2 L = 350 m,
    P about 1 MW of 4.3 MW, the rest goes across the field."""
    length, width, radii = 175.0, 0.07, (5.5, 0.5)
    print("# W7-X: parallel MW, carbon %, target eV, upstream eV, radiated share")
    for power in (1e6, 2e6, 4.3e6):
        flux = power * length / (4 * pi**2 * radii[0] * radii[1] * width)
        for carbon in (0.0, 0.0167):
            o, = run([({"flux": flux, "density": 5e19, "length": length, "length_divertor": 30.0,
                        "species": "C", "concentration": carbon}, None)])
            state = (f"{o['target_temperature']:7.1f}{o['upstream_temperature']:7.0f}"
                     f"{o['radiated']:7.2f}" if "target_temperature" in o else "   below 1")
            print(f"{power / 1e6:5.1f}{100 * carbon:6.2f}{state}")


if __name__ == "__main__":
    database()
    discharge()
    curve()
    island()
