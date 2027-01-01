"""Adds the groups of the protocol to the standard set STD5 of the ITPA database.

Usage: prepare.py STD5.csv OUTPUT.csv. STD5.csv: https://osf.io/download/38htb/ (CC-BY 4.0)
"""
import csv
import hashlib
import sys

SHA256 = "67601c2da5c51f90cf6298ff499cccc74d09ac80c2b98c7dde0d8db3ebb9ac5b"
SAME_DEVICE = {"AUGW": "AUG", "JETILW": "JET"}
SPHERICAL = {"MAST", "NSTX", "START"}

source, target = sys.argv[1:]
with open(source, "rb") as file:
    if hashlib.sha256(file.read()).hexdigest() != SHA256:
        sys.exit("another version of STD5.csv")
with open(source, newline="") as file, open(target, "w", newline="") as out:
    rows = csv.DictReader(file)
    table = csv.DictWriter(out, rows.fieldnames + ["CLASS", "DEVICE", "DISCHARGE"])
    table.writeheader()
    for row in rows:
        row["CLASS"] = "spherical" if row["TOK"] in SPHERICAL else "conventional"
        row["DEVICE"] = SAME_DEVICE.get(row["TOK"], row["TOK"])
        row["DISCHARGE"] = row["TOK"] + row["SHOT"]
        table.writerow(row)
