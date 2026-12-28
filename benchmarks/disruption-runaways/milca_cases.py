"""Program current_quench on the cases of dream.csv.

Usage: milca_cases.py PROGRAM WORK
"""
import csv
import re
import subprocess
import sys
from pathlib import Path

program, work = sys.argv[1], Path(sys.argv[2])
work.mkdir(exist_ok=True)
# 1000 runaway electrons per m^3 at the speed of light [A/m^2]
SEED = 1e3 * 1.602176634e-19 * 2.99792458e8
print("case: quench time [ms] MILCA, DREAM, runaway current [MA] MILCA, DREAM")
with Path(__file__).with_name("dream.csv").open() as lines:
    for row in csv.DictReader(lines):
        name = row["case"]
        nuclear, dreicer = "nuclear" in name or "deuterium" in name, "dreicer" in name
        neon, hydrogen = (8e18, 8e20) if "deuterium" in name else (1e20, 1e20)
        deck = work / f"{name}.nml"
        deck.write_text(f"""&quench major_radius = 6.2, minor_radius = 2, wall_ratio = 1.075, field = 5.3,
  current = 15e6, profile = 0.41, 1, impurity = '{'Ar' if 'argon' in name else 'Ne'}', impurity_density = {neon},
  hydrogen_density = {hydrogen}, hold_temperature = {'T' if '5eV' in name else 'F'},
  dreicer = {'T' if dreicer else 'F'}, kinetic_dreicer = F, heat_diffusivity = 0, seed_current_density = {0 if nuclear or dreicer else SEED},
  tritium_fraction = {0.5 if nuclear else 0}, photon_flux = {1e18 if nuclear else 0},
  duration = {0.15 if 'deuterium' in name else 0.1} /
""")
        text = subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout
        time, runaway = (float(re.search(re.escape(label) + r"\s+(\S+)", text).group(1)) for label in
                         ("quench time, 80 to 20 % over 0.6 [s]", "largest runaway current [A]"))
        print(f"{name:17} {time * 1e3:6.2f} {float(row['quench_time_s']) * 1e3:6.2f}"
              f"   {runaway / 1e6:6.3f} {float(row['runaway_A']) / 1e6:6.3f}")
