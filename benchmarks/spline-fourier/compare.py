"""Tables of the spline-Fourier benchmark (README.md).

For every case in RUNROOT/runs/<case>/<code>/out (MILCA, VMEC++) and, with
--gvec GVECROOT, GVECROOT/<case>/<level>/export (GVEC): the rms and max
distance of the s = 0.25 and 0.5 surfaces from the same surface of each
code's finest run (MILCA sf-REF, triangle tri-fine, VMEC++ vmecpp-201, GVEC
REF), the energy int (B^2/2 - mu0 p) dV, Newton steps and wall time.
Distances use benchmarks/label-qa/compare.py's curve distance on the 64
planes of one period.

Usage: python compare.py RUNROOT [--gvec GVECROOT]
"""
import argparse
import json
import pathlib
import re
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "label-qa"))
from compare import curve_distance, plane_of, planes  # noqa: E402

FINEST = {"sf": "sf-REF", "tri": "tri-fine", "vmecpp": "vmecpp-201", "gvec": "gvec-REF"}
SURFACES = ("0.25", "0.50")


def surface(directory, s):
    path = directory / f"surface_s{s}.txt"
    if not path.exists():
        return None
    rows = np.loadtxt(path)
    if rows.shape[1] == 4:  # GVEC export: phi theta R Z, no |B|
        rows = np.column_stack([rows, np.ones(len(rows))])
    return planes(rows)


def distance(points, reference):
    """rms and max distance of the points' surface from the reference one."""
    d = []
    for p, rows in points.items():
        d.append(curve_distance(plane_of(reference, p)[:, 2:5], rows[:, 2:5])[0])
    d = np.concatenate(d)
    return np.sqrt(np.mean(d**2)), d.max()


def milca_run(directory):
    out = directory / "out"
    info = {"out": out}
    log = directory / "run.log"
    if log.exists():
        m = re.search(r"exit (\d+) wall (\d+) ms", log.read_text())
        if m:
            info["exit"], info["wall"] = int(m.group(1)), int(m.group(2)) / 1000
    summary = out / "summary.json"
    if summary.exists():
        s = json.loads(summary.read_text())
        info["energy"] = s.get("energy_T2m3")
        info["steps"] = s.get("newton_steps", s.get("iterations"))
    return info


def gvec_run(directory):
    info = {"out": directory / "export"}
    result = directory / "result.txt"
    if result.exists():
        for line in result.read_text().splitlines():
            key, _, value = line.partition(" ")
            value = value.strip().split()
            if not value:
                continue
            if key == "W":
                info["energy"] = float(value[0])
            elif key == "iterations":
                info["steps"] = int(value[0])
            elif key in ("wall_time_minimize_s", "wall_s", "wall"):
                info["wall"] = float(value[0])
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=pathlib.Path)
    ap.add_argument("--gvec", type=pathlib.Path)
    a = ap.parse_args()
    for case_dir in sorted((a.root / "runs").iterdir()):
        case = case_dir.name
        runs = {d.name: milca_run(d) for d in sorted(case_dir.iterdir()) if d.is_dir()}
        if a.gvec and (a.gvec / case).is_dir():
            for d in sorted((a.gvec / case).iterdir()):
                if (d / "export").is_dir():
                    runs[f"gvec-{d.name}"] = gvec_run(d)
        refs = {code: runs[name]["out"] for code, name in FINEST.items() if name in runs}
        print(f"== {case}")
        header = "run".ljust(14) + "exit  wall/s   steps  energy/T^2m^3          "
        header += "  ".join(f"s{s} vs {r} rms/max m".ljust(28) for r in refs for s in SURFACES)
        print(header)
        for name, info in runs.items():
            line = f"{name:14s}{info.get('exit', '-')!s:>4} {info.get('wall', float('nan')):8.1f} "
            line += f"{info.get('steps', '-')!s:>7}  {info.get('energy', float('nan')):22.15e}"
            for code, ref in refs.items():
                for s in SURFACES:
                    mine, theirs = surface(info["out"], s), surface(ref, s)
                    if mine is None or theirs is None:
                        line += "  " + "-".ljust(28)
                        continue
                    rms, mx = distance(mine, theirs)
                    line += f"  {rms:10.3e} {mx:10.3e}".ljust(30)
            print(line)


if __name__ == "__main__":
    main()
