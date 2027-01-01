"""Tables of the cases ripple, hole and curved.

Usage: tables.py groups.csv ripple-source.csv OUTPUT_DIRECTORY. groups.csv: ../scaling-engine/prepare.py.
ripple-source.csv: markers in figure 5 of Yamada et al., IAEA-FEC 2004, EX/1-5,
https://www.osti.gov/etdeweb/servlets/purl/20633172, columns configuration, effective_ripple, measured_over_iss04.
Prints the points for cases/hole.nml and cases/curved.nml.
"""
import csv
import math
import sys
from pathlib import Path

INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
with open(sys.argv[1], newline="") as file:
    rows = list(csv.DictReader(file))
out = Path(sys.argv[3])


def log_mean(chosen, name):
    return sum(math.log(abs(float(r[name]))) for r in chosen) / len(chosen)


def write(name, table):
    with open(out / name, "w", newline="") as file:
        writer = csv.DictWriter(file, table[0].keys())
        writer.writeheader()
        writer.writerows(table)


devices = {r["DEVICE"]: [q for q in rows if q["DEVICE"] == r["DEVICE"]] for r in rows}
between = [d for d, r in devices.items() if 1.5 < math.exp(log_mean(r, "RGEO")) < 2.9]
write("hole.csv", [r for r in rows if r["DEVICE"] not in between])
mean = ", ".join(f"{math.exp(log_mean(devices['AUG'], i)):.5g}" for i in INPUTS)
print(f"! without {', '.join(between)}. Measured in ASDEX Upgrade: {math.exp(log_mean(devices['AUG'], 'TAUTH')):.5g} s")
print(f"&point label = 'AUG', values = {mean} /")
centre = log_mean(rows, "IP")
write("curved.csv", [r | {"CURVED": repr(math.exp((math.log(abs(float(r["IP"]))) - centre) ** 2))} for r in rows])
print(f"&point label = 'ITER, 15 MA', values = 15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5, {math.exp((math.log(15) - centre) ** 2):.6g} /")
with open(sys.argv[2], newline="") as file:
    write("ripple.csv", [{"DEVICE": r["configuration"].split(",")[0], "RIPPLE": r["effective_ripple"], "FACTOR": r["measured_over_iss04"]}
                         for r in csv.DictReader(file)])
