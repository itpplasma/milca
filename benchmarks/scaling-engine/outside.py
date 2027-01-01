"""Plasmas of the full ITPA database on devices that are in no fit, as input for scaling_law.

Usage: outside.py DB5.2.3.csv STD5.csv. DB5.2.3.csv: https://osf.io/download/6b1d0c484f5fdf90dc1bbc5a/ (CC-BY 4.0)
Prints one namelist &point per device and phase with the geometric means of its rows, and the measured
geometric mean of the confinement time. The conversion of units is checked on the rows of STD5.
"""
import csv
import sys

import numpy as np


def number(text):
    try:
        return abs(float(text))
    except ValueError:
        return float("nan")


def inputs(row):
    v = {k: number(row[k]) for k in ("TAUTH", "IP", "BT", "NEL", "PLTH", "RGEO", "KAPPAA", "AMIN", "MEFF")}
    return [v["TAUTH"], v["IP"] / 1e6, v["BT"], v["NEL"] / 1e19, v["PLTH"] / 1e6, v["RGEO"], 1 + number(row["DELTA"]),
            v["KAPPAA"], v["AMIN"] / v["RGEO"], v["MEFF"]]


NAMES = ["TAUTH", "IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
with open(sys.argv[1], newline="", encoding="latin-1") as file:
    full = list(csv.DictReader(file))
with open(sys.argv[2], newline="") as file:
    standard = {(r["TOK"], r["SHOT"], f"{float(r['TIME']):.5f}"): [number(r[c]) for c in NAMES] for r in csv.DictReader(file)}
differences = []
for r in full:
    key = (r["TOK"], r["SHOT"], f"{number(r['TIME']):.5f}")
    if key in standard:
        difference = np.abs(np.log(np.array(inputs(r)) / np.array(standard[key])))
        if np.all(np.isfinite(difference)):
            differences.append(difference)
for text, share in (("median", 50), ("95 %", 95), ("largest", 100)):
    print(f"! {len(differences)} rows of STD5, {text} difference of a logarithm:",
          ", ".join(f"{n} {d:.1e}" for n, d in zip(NAMES, np.percentile(differences, share, axis=0))))
for device in ("T10", "TEXTOR", "TUMAN3M"):
    for phase in sorted({r["PHASE"] for r in full if r["TOK"] == device}):
        rows = np.array([inputs(r) for r in full if r["TOK"] == device and r["PHASE"] == phase])
        rows = rows[np.all(np.isfinite(rows) & (rows > 0), 1)]
        if len(rows):
            mean = np.exp(np.log(rows).mean(0))
            print(f"! {len(rows)} rows, measured {mean[0]:.4f} s")
            print(f"&point label = '{device} {phase}', values = " + ", ".join(f"{v:.4g}" for v in mean[1:]) + " /")
