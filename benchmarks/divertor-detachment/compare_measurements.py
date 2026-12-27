"""Compares the program with measured detachment. Nothing in the program is fitted to these data.

1. Nitrogen concentration of partially detached outer targets in ASDEX Upgrade and JET, Fig. 8
   of Henderson et al. (2021), 10.1016/j.nme.2021.101000. The figure gives every measurement
   beside its regression. The density follows from the regression, Eq. (6) at 6.25 MW in JET
   and Eq. (4) at 2.7 MW, 0.8 MA in ASDEX Upgrade, where only the product of both is known.
2. ASDEX Upgrade 39520, values in the text of Body et al. (2025), Sec. 7.4,
   10.1088/1741-4326/ade4d9.
3. Target temperature against concentration, Fig. 9 of Henderson et al. (2021).
4. W7-X 20180814.024, values in the text of Schmitz et al. (2021),
   10.1088/1741-4326/abb51e, 35 % of the power radiated: 3.0 MW/m^2 at the target, 40 eV there,
   90 eV (Thomson scattering) and 40 eV (helium beam) upstream, 4 to 6e19 1/m^3. Effective
   charge 1.5: at most 1.7 % carbon.
"""

import csv
from math import radians, sin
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
    """Parallel heat flux at the target from the measured 3.0 MW/m^2 across it and the angle of
    incidence, 2 degrees by design (Feng et al. 2022). The upstream heat flux
    follows by bisection. Half of the line from target to target of 180 m, pitch 2.5e-3 (Feng et
    al., EPS 2008, Table 1, enlarged islands as in this discharge), diffusivity of electrons
    plus ions 3 m^2/s (Feng et al. 2021). Without cross-field conduction the pitch is 0."""
    measured = 3.0e6
    print("# W7-X, 35 % radiated: angle, density 1e19/m3, half length m, carbon %, pitch, "
          "diffusivity | upstream MW/m2, target eV (measured 40), upstream eV (40 and 90), "
          "radiated")
    base = {"angle": 2.0, "density": 5e19, "length": 90.0, "carbon": 0.0, "pitch": 0.0,
            "diffusivity": 3.0}
    across = {**base, "pitch": 2.5e-3}
    for c in (base, across, {**across, "angle": 1.0}, {**across, "angle": 3.0},
              {**across, "density": 4e19}, {**across, "density": 6e19},
              {**across, "length": 140.0},
              {**across, "carbon": 0.005}, {**across, "carbon": 0.0167},
              {**across, "pitch": 1.5e-3}, {**across, "pitch": 1e-3}):
        target = measured / sin(radians(c["angle"]))
        low, high = target, 10 * target
        for _ in range(30):
            flux = (low * high) ** 0.5
            o, = run([({"flux": flux, "density": c["density"], "length": c["length"],
                        "length_divertor": c["length"] / 4, "species": "C",
                        "concentration": c["carbon"], "pitch": c["pitch"],
                        "diffusivity": c["diffusivity"]}, None)])
            low, high = (flux, high) if o.get("target_flux", 0) < target else (low, flux)
        if abs(o.get("target_flux", 0) / target - 1) > 1e-3:
            print(f"{100 * c['carbon']:.2f} % carbon: no hot state with this flux, the target "
                  "jumps to the cold one")
            continue
        print(f"{c['angle']:4.0f}{c['density'] / 1e19:5.0f}{c['length']:6.0f}"
              f"{100 * c['carbon']:6.2f}{c['pitch']:8.4f}{c['diffusivity']:5.1f} |"
              f"{flux / 1e6:7.0f}{o['target_temperature']:7.1f}{o['upstream_temperature']:7.0f}"
              f"{o['radiated']:7.2f}")


if __name__ == "__main__":
    database()
    discharge()
    curve()
    island()
