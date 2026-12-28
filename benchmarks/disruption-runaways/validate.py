"""Program current_quench against the discharges of experiments.csv and thresholds.csv.

Usage: validate.py PROGRAM WORK
"""
import csv
import re
import statistics
import subprocess
import sys
from pathlib import Path

program, work = sys.argv[1], Path(sys.argv[2])
work.mkdir(exist_ok=True)


def table(name):
    with Path(__file__).with_name(name).open() as lines:
        return list(csv.DictReader(line for line in lines if not line.startswith("#")))


def value(text, label):
    found = re.search(re.escape(label) + r"\s+([-+.\dE ]+)", text).group(1)
    return [float(x) for x in found.split()]


durations = [30, 60, 100, 200]
ratios = {"time": [], "runaway": []}
print("discharge  quench time [ms]: model +- input +- laws, measured  runaway current [kA]: with and "
      "without Dreicer rate, measured")
for row in table("experiments.csv"):
    deck = work / (row["discharge"].replace(" ", "_") + ".nml")
    def run(dreicer, more=""):
        deck.write_text(f"""&quench major_radius = {row['major_radius_m']}, minor_radius = {row['minor_radius_m']},
  elongation = {row['elongation']}, wall_ratio = {row['wall_ratio']}, field = {row['field_T']},
  current = {row['current_A']}, profile = 2, {row['profile_exponent']}, hydrogen_density = {row['deuterium_m3']},
  impurity = 'Ar', impurity_density = {row['argon_m3']}, density_error = 0.1, impurity_error = 0.5,
  duration = 0.2, dreicer = {dreicer} {more} /
""")
        return subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout

    text = run("F")
    time = value(text, "quench time, 80 to 20 % over 0.6 [s]")
    quiet = value(text, "largest runaway current [A]")[0]
    runaway = value(text, "largest runaway current with the Dreicer rate of complete screening [A]")[0]
    measured = float(row["quench_time_s"])
    if time[0] > 0:
        ratios["time"].append(time[0] / measured)
    if row["runaway_A"] != "-":
        ratios["runaway"].append(runaway / float(row["runaway_A"]))
        known = f"{float(row['runaway_A'])/1e3:.0f}"
    else:
        known = "< 70"
    print(f"{row['discharge']:10} {time[0]*1e3:6.2f} {time[2]*1e3:6.2f} {time[3]*1e3:6.2f} {measured*1e3:6.1f}"
          f"   {runaway/1e3:8.1f} {quiet/1e3:8.1f} {known:>6}")
    if row["core_temperature_eV"] == "-":
        continue
    # The duration of the thermal quench is not measured
    seeded = [value(run("F", f"core_temperature = {row['core_temperature_eV']}, thermal_quench_time = {t}e-6"),
                    "largest runaway current [A]")[0] / 1e3 for t in durations]
    print("  with the hot tail of thermal quenches of", durations, "us:", "".join(f"{x:7.0f}" for x in seeded), "kA")
for name, list_ in ratios.items():
    print(f"model/measurement, {name}: median {statistics.median(list_):.2f}, range {min(list_):.2f} to "
          f"{max(list_):.2f}, {len(list_)} discharges")

onset = []
for row in table("thresholds.csv"):
    deck = work / "threshold.nml"
    # The temperature enters the Coulomb logarithm only. The energies of the bulk are near 1 keV
    deck.write_text(f"""&quench major_radius = 1.7, minor_radius = 0.5, current = 1e3, field = 0,
  hydrogen_density = {float(row['density_1e20_m3'])*1e20}, temperature = 500, hold_temperature = T,
  duration = 1e-6 /
""")
    text = subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout
    onset.append(float(row["electric_field_V_m"]) / value(text, "critical field of the free electrons")[0])
    print(f"{row['device']:14} onset field over critical field {onset[-1]:.1f}")
print(f"onset over critical field: median {statistics.median(onset):.1f}, range {min(onset):.1f} to {max(onset):.1f}")
