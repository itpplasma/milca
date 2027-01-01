#!/usr/bin/env python3
"""Breeding and shielding against the torus in OpenMC, against PROCESS and published designs.

    PYTHONPATH=PROCESS_SOURCE python neutrons.py DEVICE_ENGINEERING shield_torus.csv > neutrons.csv
"""
import csv
import math
import subprocess
import sys
import tempfile

from process.models.blankets.hcpb import _tf_unit_nuclear_heating

ROWS = csv.writer(sys.stdout, lineterminator="\n")


def run(**case):
    with tempfile.NamedTemporaryFile("w", suffix=".in") as deck:
        deck.write(f"&neutrons title='', {', '.join(f'{k}={v!r}' for k, v in case.items())} /\n")
        deck.flush()
        text = subprocess.run([sys.argv[1], deck.name], check=True, capture_output=True, text=True).stdout
    return {line[2:46].strip(): float(line[46:58]) for line in text.splitlines() if " +- " in line}


def row(check, case, milca, reference, source):
    ROWS.writerow([check, case, f"{milca:.5g}", f"{reference:.5g}", f"{100 * (milca / reference - 1):.1f}", source])


ROWS.writerow(["check", "case", "milca", "reference", "deviation_percent", "source"])
for r in csv.DictReader(open(sys.argv[2])):
    got = run(blanket_name=r["blanket"], shield_name="steel_water", blanket_thickness=float(r["blanket_cm"]) / 100,
              shield_thickness=0.3, coverage=float(r["coverage"]))
    row("tritium", f"{r['blanket']} {r['blanket_cm']} cm, coverage {float(r['coverage']):.2f}", got["tritium per neutron"],
        float(r["tritium"]), "OpenMC torus")


def heat(name, blanket, shield, **more):
    return run(blanket_name=name, shield_name=more.get("shield_name", "steel_water"), blanket_thickness=blanket,
               shield_thickness=shield, wall_load=1e6)["heat of the coil per area of the wall [W/m^2]"[:44]]


# Lengths for a tenth of the heat [cm]. PROCESS: tungsten carbide with 13 % water and 10 % steel in its width, fitted to MCNP,
# exp(-16.69*0.9*width); ceramic blanket of 2.5 t/m^3, and shield by their mass
carbide = {"shield_name": "carbide_water"}
row("tenth", "carbide shield behind 20 cm of ceramic [cm]",
    20 * math.log(10) / math.log(heat("ceramic", 0.2, 0.3, **carbide) / heat("ceramic", 0.2, 0.5, **carbide)),
    100 * math.log(10) / (16.69 * 0.9), "PROCESS")
row("tenth", "ceramic blanket, 20 to 70 cm [cm]", 50 * math.log(10) / math.log(heat("ceramic", 0.2, 0.4) / heat("ceramic", 0.7, 0.4)),
    50 * math.log(10) / math.log(_tf_unit_nuclear_heating(0.2 * 2.505, 1, 1) / _tf_unit_nuclear_heating(0.7 * 2.505, 1, 1)), "PROCESS")
density = 0.6 * 7.9 + 0.4 * 0.9
row("tenth", "steel and water by its mass [t/m^2]",
    0.2 * density * math.log(10) / math.log(heat("ceramic", 0.7, 0.3) / heat("ceramic", 0.7, 0.5)),
    math.log(10) / math.log(_tf_unit_nuclear_heating(1, 1, 1) / _tf_unit_nuclear_heating(1, 2, 1)), "PROCESS")

# ARIES-CS full blanket: 5.4 + 63 cm with lead-lithium, 32 cm shield and 28 cm vessel, 35 cm of manifolds left out. Its limit
# 1e19 n/cm^2 in 40 years at full power
got = run(blanket_name="lead_lithium", shield_name="steel_water", blanket_thickness=0.63, shield_thickness=0.60, wall_load=5.3e6,
          full_power_years=40.0, highest_fluence=1e23)
row("design", "ARIES-CS multiplication", got["multiplication of the neutron power"], 1.16, "El-Guebaly 2008")
row("design", "ARIES-CS fast fluence over its limit, reference the limit", got["fast fluence over the highest allowed"], 1, "El-Guebaly 2008")
# ARC: 3e18 n/cm^2 after 9 years, mean neutron load 0.8 of 2.5 MW/m^2 of fusion power, 0.85 m for vessel, FLiBe and titanium hydride
for blanket in (0.2, 0.3, 0.4):
    got = run(blanket_name="flibe", shield_name="titanium_hydride", blanket_thickness=blanket, shield_thickness=0.78 - blanket,
              wall_load=2.0e6, full_power_years=9.0, highest_fluence=3e22)
    row("design", f"ARC fast fluence, {100 * blanket:.0f} of 78 cm FLiBe", got["fast fluence over the highest allowed"], 1, "Sorbom 2015")
