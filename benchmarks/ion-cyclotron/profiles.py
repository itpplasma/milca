"""Power inside of every surface over that of the wave, from AORSA (out38: E.J) and MILCA (field.log).

Usage: profiles.py DIRECTORY [DIRECTORY ...]; each holds out15, out38.zst and field.log
"""
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

NAMES = "electrons|majority ions|minority ions"


def aorsa(path):
    """rho and the power of electrons, majority and minority: three blocks of six numbers per line,
    found by their last values, which are close to the powers in out15."""
    text = (path/"out15").read_text()
    total = [float(x) for x in re.findall(rf"power absorbed by (?:{NAMES}) = +(\S+) Watts", text)[:3]]
    points = int(re.search(r"nnodex *= *(\d+)", text)[1])//2
    rows = -(-points//6)
    out = subprocess.run(["zstd", "-dcq", path/"out38.zst"], capture_output=True, text=True, check=True)
    lines = out.stdout.splitlines()

    def value(line):
        try:
            return float(line[-12:])
        except ValueError:
            return np.nan

    last = np.array([value(line) for line in lines])
    near = [abs(last[s*rows:len(last) - (2 - s)*rows]/total[s] - 1) < 0.03 for s in range(3)]
    end = np.flatnonzero(near[0] & near[1] & near[2])[0]
    blocks = [lines[end + s*rows - rows + 1:end + s*rows + 1] for s in range(3)]
    numbers = [[float(line[k:k + 12]) for line in b for k in range(0, len(line), 12)] for b in blocks]
    return np.linspace(0, 1, points), np.array(numbers)/1e6


def milca(file):
    lines = file.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("#   rho")) + 1
    rows = []
    for line in lines[start:]:
        if line.startswith("#"):
            break
        rows.append([float(x) for x in line.split()])
    rows = np.array(rows)
    return np.arange(1, len(rows) + 1)/len(rows), rows[:, rows.shape[1]//2 + 1:].T


if __name__ == "__main__":
    print("| Case, modes | rho | AORSA e, majority, heated | MILCA |\n|---|---|---|---|")
    for name in sys.argv[1:]:
        path = Path(name)
        rho, power = aorsa(path)
        edge, inside = milca(path/"field.log")
        other = np.array([np.interp(edge, rho, p) for p in power])
        for k in range(3, len(edge), 4):
            print(f"| {path.name} | {edge[k]:.1f} | " + ", ".join(f"{x:.3f}" for x in other[:, k])
                  + " | " + ", ".join(f"{x:.3f}" for x in inside[:, k]) + " |")
        off = abs(other - inside).max(0)
        print(f"{path.name}: largest difference {off.max():.4f}, from rho = 0.2 {off[edge > 0.199].max():.4f}")
