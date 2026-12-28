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


def run(row, more=""):
    """Text of the program, quench time by the rule of the experiment [ms], runaway current [kA]."""
    name = f"{row['discharge'].replace(' ', '_')}{abs(hash(more)) % 10**8}"
    deck, series = work / f"{name}.nml", work / f"{name}.dat"
    deck.write_text(f"""&quench major_radius = {row['major_radius_m']}, minor_radius = {row['minor_radius_m']},
  elongation = {row['elongation']}, wall_ratio = {row['wall_ratio']}, field = {row['field_T']},
  current = {row['current_A']}, profile = 2, {row['profile_exponent']}, hydrogen_density = {row['deuterium_m3']},
  impurity = 'Ar', impurity_density = {row['argon_m3']}, density_error = 0.1, impurity_error = 0.5,
  duration = 0.3, series_file = '{series}' {more} /
""")
    text = subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout
    time = value(text, "quench time, 80 to 20 % over 0.6 [s]")[0]
    if row["discharge"].startswith("AUG"):
        # From the start to |dI/dt| < 25 kA/ms
        states = [[float(x) for x in line.split()] for line in series.open() if line[0] != "#"]
        rate = [(a[0], (a[1] - b[1]) / (b[0] - a[0])) for a, b in zip(states, states[1:])]
        fastest = max(rate, key=lambda x: x[1])[0]
        time = next(t for t, r in rate if t > fastest and r < 25e6)
    return time * 1e3, value(text, "largest runaway current [A]")[0] / 1e3


rows = table("experiments.csv")
print("ASDEX Upgrade: time constant of the wall [ms], quench time [ms] and over the measured one")
aug = [row for row in rows if row["discharge"].startswith("AUG")]
for wall in 0, 10, 5, 3:
    times = [run(row, f", wall_time = {wall}e-3")[0] for row in aug]
    ratio = [t / float(row["quench_time_s"]) / 1e3 for t, row in zip(times, aug)]
    print(f"{wall or 'ideal':>6}", "".join(f"{t:6.2f}" for t in times), "  ", "".join(f"{x:6.2f}" for x in ratio),
          f"  median {statistics.median(ratio):.2f}")
print("runaway current [kA] at 5 ms: no hot tail, thermal quenches of 30, 60, 100, 200 us, measured")
for row in aug:
    hot = [f", core_temperature = {row['core_temperature_eV']}, thermal_quench_time = {t}e-6" for t in (30, 60, 100, 200)]
    print(row["discharge"], "".join(f"{run(row, ', wall_time = 5e-3' + more)[1]:8.1f}" for more in ["", *hot]),
          f"{float(row['runaway_A'])/1e3:8.0f}")
# At 5 eV the field exceeds 0.05 of the Dreicer field. Field lines cool to about 100 eV, radiation takes over (aug source)
print("JET from 100 eV: diffusivity [m^2/s] or delta B/B, quench time [ms], runaway current [kA] without and with their losses")
for row in rows:
    if not row["discharge"].startswith("JET"):
        continue
    print(row["discharge"], f"measured {float(row['quench_time_s'])*1e3:.0f} ms, runaway current [A] {row['runaway_A']}")
    for heat in 1, 10, 100:
        print(f"  {heat:4} m^2/s", "%8.1f %8.1f" % run(row, f", temperature = 100, heat_diffusivity = {heat}"))
    for wander in 3e-4, 1e-3, 3e-3, 1e-2:
        # (7a) with the length pi R of the field lines, as for the heat
        radius = float(row["minor_radius_m"]) * float(row["elongation"])**0.5
        loss = radius**2 / (2.405**2 * 3.1416 * 2.998e8 * float(row["major_radius_m"]) * wander**2)
        time, kept = run(row, f", temperature = 100, stochastic_field = {wander}")
        print(f"  {wander:4.0e}      {time:8.1f} {kept:8.1f}",
              f"{run(row, f', temperature = 100, stochastic_field = {wander}, confinement_time = {loss}')[1]:8.1f}")

onset = []
for row in table("thresholds.csv"):
    deck = work / "threshold.nml"
    # The temperature enters the Coulomb logarithm only. The energies of the bulk are near 1 keV
    deck.write_text(f"""&quench major_radius = 1.7, minor_radius = 0.5, current = 1e3, field = 0,
  hydrogen_density = {float(row['density_1e20_m3'])*1e20}, temperature = 500, hold_temperature = T, dreicer = F, kinetic_dreicer = F,
  duration = 1e-6 /
""")
    text = subprocess.run([program, deck], capture_output=True, text=True, check=True).stdout
    onset.append(float(row["electric_field_V_m"]) / value(text, "critical field of the free electrons")[0])
    print(f"{row['device']:14} onset field over critical field {onset[-1]:.1f}")
print(f"onset over critical field: median {statistics.median(onset):.1f}, range {min(onset):.1f} to {max(onset):.1f}")
