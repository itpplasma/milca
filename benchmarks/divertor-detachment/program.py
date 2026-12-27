"""Runs the program divertor_detachment on many cases and reads its output."""

import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROGRAM = os.environ.get("DIVERTOR_DETACHMENT", str(ROOT / "build/divertor_detachment"))
ROWS = {
    "target temperature eV": "target_temperature",
    "upstream temperature eV": "upstream_temperature",
    "divertor temperature eV": "divertor_temperature",
    "concentration": "concentration",
    "target heat flux W/m2": "target_flux",
    "target density 1/m3": "target_density",
    "radiated share": "radiated",
    "cross-field share": "lost",
}


def group(name, values):
    def text(value):
        if isinstance(value, (list, tuple)):
            return ", ".join(map(text, value))
        return f"'{value}'" if isinstance(value, str) else repr(float(value))

    return f"&{name} " + ", ".join(f"{k} = {text(v)}" for k, v in values.items()) + " /\n"


def run(cases):
    """cases: pairs of the namelists line and tokamak (or None). One dictionary per case."""
    with tempfile.NamedTemporaryFile("w", suffix=".nml") as file:
        for line, tokamak in cases:
            file.write(group("line", line) + (group("tokamak", tokamak) if tokamak else ""))
        file.flush()
        text = subprocess.run([PROGRAM, file.name], capture_output=True, text=True, check=True)
    results = []
    for line in text.stdout.splitlines():
        if line.startswith("# flux"):
            word = line.split()
            results.append({"flux": float(word[2]), "expansion": float(word[-1])})
        elif line.startswith("largest"):
            results[-1]["largest"] = float(line.split()[2])
            results[-1]["largest_at"] = float(line.split()[7])
        elif line[:24].strip() in ROWS:
            value, _, sigma = map(float, line[24:].split())
            results[-1][ROWS[line[:24].strip()]] = value
            results[-1]["sigma_" + ROWS[line[:24].strip()]] = sigma
    assert len(results) == len(cases)
    return results
