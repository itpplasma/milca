"""Shares of the species in the absorbed power from AORSA (out15: E.J) and MILCA.

Usage: compare.py DIRECTORY [DIRECTORY ...]; each holds out15, milca.log and field.log
"""
import re
import sys
from pathlib import Path


def aorsa(directory):
    text = (directory/"out15").read_text()
    shares = re.findall(r"power absorbed by (?:electrons|m\w+ ions|3rd ion species)"
                        r" = +\S+ +Watts += +(\S+) %", text)
    return [float(x)/100 for x in shares[:4]]


def milca(file):
    lines = file.read_text().splitlines()
    k = lines.index("# species, share of the absorbed power")
    shares = []
    for line in lines[k + 1:]:
        if line.startswith("#"):
            break
        shares.append((line.split()[0], float(line.split()[1])))
    return shares


print("| Case, modes | Species | AORSA | MILCA, tensor as in AORSA | MILCA |\n|---|---|---|---|---|")
for name in sys.argv[1:]:
    path = Path(name)
    rows = zip(aorsa(path), milca(path/"field.log"), milca(path/"milca.log"))
    for a, (species, field), (_, centred) in rows:
        print(f"| {path.name} | {species} | {a:.4f} | {field:.4f} | {centred:.4f} |")
