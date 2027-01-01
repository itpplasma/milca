#!/usr/bin/env python3
"""Largest field at the coils and critical surfaces against PROCESS and published designs.

    PYTHONPATH=PROCESS_SOURCE python magnets.py DEVICE_ENGINEERING [COILS_W7X] > magnets.csv

PROCESS (MIT licence, https://github.com/ukaea/PROCESS, versions in README.md) is imported, its
functions get the fields, temperatures, strains and sections that device_engineering gets.
"""
import csv
import itertools
import math
import subprocess
import sys
import tempfile

from process.models import superconductors as sc
from process.models.tfcoil import superconducting as tf

PROGRAM = sys.argv[1]
ROWS = csv.writer(sys.stdout, lineterminator="\n")
MU0 = 4e-7 * math.pi


def run(cases):
    """Results of the program for a list of namelists: list of {label: value}"""
    with tempfile.NamedTemporaryFile("w", suffix=".in") as deck:
        for case in cases:
            deck.write("&magnet " + ", ".join(f"{k}={v!r}" for k, v in case.items()) + " /\n")
        deck.flush()
        text = subprocess.run([PROGRAM, deck.name], check=True, capture_output=True, text=True).stdout
    out = []
    for line in text.splitlines():
        if line.startswith("#"):
            out.append({})
        elif " +- " in line:
            out[-1][line[2:46].strip()] = float(line[46:58])
    return out


def row(check, case, milca, reference, source):
    ROWS.writerow([check, case, f"{milca:.5g}", f"{reference:.5g}", f"{100 * (milca / reference - 1):.2f}", source])


def legs():
    """Ratio of the largest to the axisymmetric field: bars of MILCA, fit in PROCESS"""
    cases, reference = [], []
    for n, wide, deep in itertools.product((16, 18, 20), (0.4, 0.5, 0.6, 0.7, 0.8), (0.26, 0.4, 0.55, 0.7)):
        centre, slope = 3.0, math.tan(math.pi / n)
        most = 2 * centre * slope / (1 - deep * slope)
        depth, width = deep * most, wide * most
        if width > (2 * centre - depth) * slope:
            continue
        cases.append(dict(title="", field=5.0, major_radius=8.0, coils=n, inner_radius=centre,
                          outer_radius=14.0, depth=depth, width=width))
        reference.append((n, wide, deep, tf._ripple_field_ratio(tf._ripple_fit_coefficients(n), wide, deep)))
    for got, (n, wide, deep, ratio) in zip(run(cases), reference):
        mean = got["axisymmetric field at the winding pack [T]"]
        row("ripple", f"n={n} t={wide} z={deep}", got["largest field at the conductor [T]"] / mean, ratio, "PROCESS")


def surfaces():
    """Critical current density of the superconductor at equal field, temperature and strain"""
    points, label = [], "critical current density [A/mm^2]"
    for b, t, e in itertools.product((8.0, 11.0, 13.0), (4.5, 6.0), (-0.0025, -0.005, -0.007)):
        points.append(("Nb3Sn", b, t, e))
    points += [("NbTi", b, t, 0.0) for b, t in itertools.product((3.0, 5.0, 7.0), (1.9, 4.2, 5.0))]
    points += [("REBCO", b, t, 0.0) for b, t in itertools.product((8.0, 12.0, 19.0), (4.2, 20.0, 30.0))]
    cases = [dict(title="", given_field=b, given_density=1e7, share=1.0, conductor=s, temperature=t,
                  strain=e, **({"measured_density": 1e9} if s == "REBCO" else {})) for s, b, t, e in points]
    model = sc.SuperconductorModel
    tape = None
    for got, (s, b, t, e) in zip(run(cases), points):
        case = f"{s} B={b} T={t} strain={e}"
        if s == "Nb3Sn":
            for name, f, m in (("ITER strand", sc.itersc, model.ITER_NB3SN),
                               ("WST strand", sc.western_superconducting_nb3sn, model.WST_NB3SN)):
                j = f(t, b, e, m.b_crit_zero_field_strain, m.temp_crit_zero_field_strain)[0]
                row("surface", case, got[label], j / 1e6, "PROCESS " + name)
        elif s == "NbTi":
            m = model.OLD_LUBELL_NBTI
            j = sc.jcrit_nbti(t, b, 1e10, m.b_crit_zero_field_strain, m.temp_crit_zero_field_strain)[0]
            row("surface", case, got[label], j / 1e6, "PROCESS Lubell")
        else:
            # The density of a tape is an input of both, so only the dependence on B and T compares
            m = model.HAZELTON_ZHAI_REBCO
            def law(temperature, field):
                return sc.hijc_rebco(temperature, field, m.b_crit_zero_field_strain,
                                     m.temp_crit_zero_field_strain, 4e-3, 1e-6, 65e-6)[0]
            tape = tape or law(4.2, 19.0)
            row("surface", case + " over 19 T and 4.2 K", got[label] / 1e3, law(t, b) / tape, "PROCESS Hazelton-Zhai")


def published():
    """ITER Plant Description Document 2.1 (2001), tables 2.1.3-1 to 2.1.3-4"""
    label = "critical current density [A/mm^2]"
    source = "ITER PDD 2.1 (2001)"
    def density(s, b, t, e):
        return run([dict(title="", given_field=b, given_density=1e7, share=1.0, conductor=s, temperature=t, strain=e)])[0][label]
    row("published", "Nb3Sn strand 12 T 4.2 K strain -0.0025", density("Nb3Sn", 12.0, 4.2, -0.0025), 650.0, source)
    row("published", "NbTi strand 5 T 4.2 K", density("NbTi", 5.0, 4.2, 0.0), 2900.0, source)
    for name, b, t, diameter, copper, strands, amperes, where in (
            ("LHC inner", 10.0, 1.9, 1.065, 1.65, 1, 515.0, "LHC Machine (2008)"),
            ("LHC outer", 9.0, 1.9, 0.825, 1.95, 1, 380.0, "LHC Machine (2008)"),
            ("W7-X", 6.0, 4.0, 0.57, 2.6, 243, 35000.0, "Rummel et al. (2012)")):
        row("specified minimum", f"NbTi {name} {b} T {t} K", density("NbTi", b, t, 0.0),
            amperes / (strands * math.pi / 4 * diameter**2 / (1 + copper)), where)
    # Conductor of W7-X with its specified critical current: margin at 4 K, 17.6 kA, 6.7 T
    area = 243 * math.pi / 4 * 0.57e-3**2 / 3.6
    margin = run([dict(title="", given_field=6.7, given_density=17600 / area, share=1.0, conductor="NbTi", temperature=4.0,
                       measured_density=density("NbTi", 5.0, 4.2, 0.0) * 1e6 * 35000 / area / (density("NbTi", 6.0, 4.0, 0.0) * 1e6))])
    row("published", "W7-X temperature margin [K]", margin[0]["temperature margin [K]"], 1.0, "Rummel et al. (2012)")
    for name, b, t, sharing, e, ratio in (("TF", 11.8, 5.0, 6.03, -0.005, 0.765), ("CS Incoloy", 13.5, 4.7, 5.8, -0.0015, 0.774),
                                          ("CS steel", 13.5, 4.7, 5.8, -0.005, 0.735)):
        row("published", f"{name} operating over critical current from its sharing temperature",
            density("Nb3Sn", b, sharing, e) / density("Nb3Sn", b, t, e), ratio, source)


def wendelstein(path):
    """Largest field of W7-X at the nominal current of 17.6 kA per turn and at 3 T on the axis; winding pack of 12 x 9 conductors of 16 mm"""
    pack = dict(title="", major_radius=5.5, coils_file=path, depth=0.192, width=0.144,
                **{f"circuit_current({i})": 17600.0 for i in range(1, 6)})
    label = "largest field at the conductor [T]"
    for name, got in zip(("17.6 kA per turn", "3 T on the axis"), run([pack, pack | {"field": 3.0}])):
        row("published", "W7-X " + name, got[label], 6.7, "Wanner (1999)")


ROWS.writerow(["check", "case", "milca", "reference", "deviation_percent", "source"])
legs()
surfaces()
published()
if len(sys.argv) > 2:
    wendelstein(sys.argv[2])
