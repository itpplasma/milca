"""Inputs of the tokamak set for rates.f90: one row per discharge, at most 40 evenly chosen discharges per device.

Usage: thin.py groups.csv OUTPUT. groups.csv: ../scaling-engine/prepare.py
"""
import csv
import math
import sys

INPUTS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
devices = {}
with open(sys.argv[1], newline="") as file:
    for row in csv.DictReader(file):
        devices.setdefault(row["DEVICE"], {}).setdefault(row["DISCHARGE"], [math.log(abs(float(row[i]))) for i in INPUTS])
lines = []
for number, discharges in enumerate(devices.values(), 1):
    rows = list(discharges.values())
    count = min(40, len(rows))
    lines += [[number] + rows[i * len(rows) // count] for i in range(count)]
with open(sys.argv[2], "w") as out:
    out.write(f"{len(lines)} {len(INPUTS)}\n")
    out.writelines(" ".join(map(repr, line)) + "\n" for line in lines)
