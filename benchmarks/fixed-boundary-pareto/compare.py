"""Accuracy against time of the fixed-boundary ladder (README.md).

For every case in RUNROOT/runs/<case>/<code>: status, wall time, solve time,
peak memory, and the largest distance (m) of the magnetic axis and of the
s = 0.25, 0.5 and 1 surfaces from the reference over the 64 planes of one
period. The error of a run is the largest of the four.

Reference: RUNROOT/decks/<case>/exact for the exact cases, otherwise the
finest MILCA inverse-map run (sf-L6). The reference audit prints the
distance of every code's levels from it, so that its self-convergence and
the approach of the independent codes can be read off.

Also prints, per case and target error, the shortest time of every code
family that reaches the target with a converged run, and writes
OUT/pareto.json and OUT/pareto-<case>.png.

Usage: python compare.py RUNROOT OUT [--reference CODE]"""
import argparse
import json
import pathlib
import re
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "label-qa"))
from compare import curve_distance, plane_of, planes  # noqa: E402

LABELS = ("axis", "0.25", "0.50", "1.00")
TARGETS = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5)
FAMILY = {"sf": "MILCA inverse", "direct": "MILCA direct", "sfs": "MILCA stationary",
          "tri": "MILCA triangle", "vmecpp": "VMEC++", "desc": "DESC", "gvec": "GVEC"}


def load_geometry(out):
    g = {}
    if (out / "axis.txt").exists():
        a = np.loadtxt(out / "axis.txt", ndmin=2)
        g["axis"] = {round(r[0], 7): r[1:3] for r in a}
    for s in LABELS[1:]:
        f = out / f"surface_s{s}.txt"
        if f.exists():
            g[s] = planes(np.loadtxt(f, ndmin=2))
    return g


def distance(run, ref, label):
    """Largest distance of the run's curve points from the reference curve of
    the same plane (surfaces), or of the axis points (axis), in m."""
    if label not in run or label not in ref:
        return float("nan")
    if label == "axis":
        d = []
        for phi, x in run["axis"].items():
            key = min(ref["axis"], key=lambda q: abs(q - phi))
            if abs(key - phi) > 1e-6:
                return float("nan")
            d.append(np.hypot(*(x - ref["axis"][key])))
        return max(d)
    d = 0.0
    for phi, rows in run[label].items():
        r = plane_of(ref[label], phi)
        # columns phi theta R Z |B|: the curve is (R, Z, |B|) at the code's angle
        d = max(d, curve_distance(r[:, 2:5], rows[:, 2:5])[0].max())
    return d


def run_info(d):
    info = {"code": d.name, "family": FAMILY.get(d.name.split("-")[0], d.name)}
    t = d / "timing.json"
    if t.exists():
        info.update(json.loads(t.read_text()))
    s = d / "out" / "summary.json"
    summary = json.loads(s.read_text()) if s.exists() else {}
    info["energy"] = summary.get("energy_T2m3")
    log = (d / "run.log").read_text(errors="replace") if (d / "run.log").exists() else ""
    solve = summary.get("time_s")
    status = "failed"
    if info["code"].startswith("vmecpp"):
        status = summary.get("status", "failed")
    elif info["code"].startswith(("desc", "gvec")):
        status = "converged" if info.get("exit") == 0 and (d / "out" / "surface_s0.50.txt").exists() else "failed"
        if info["code"].startswith("gvec") and summary.get("iterations", 0) >= 400000:
            status = "not converged"
        info["force"] = summary.get("force_normalised_vol", summary.get("max_force"))
    else:
        if info.get("exit") == 0:
            status = "not converged" if re.search(r"Newton status [1-9]|failure", log) else "converged"
            m = re.search(r"stationary: p scale *([0-9.]+) status (\d+)[^\n]*indefinite +([TF])\s*$", log, re.M)
            if m:
                info["saddle"] = m.group(3) == "T"
    if not t.exists():
        status = "missing"  # not run yet or killed before the end
    info["status"] = status
    info["solve_s"] = solve if solve is not None else info.get("wall_s")
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=pathlib.Path)
    ap.add_argument("out", type=pathlib.Path)
    ap.add_argument("--reference", default="sf-L6")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    table = {}
    for case_dir in sorted((a.root / "runs").iterdir()):
        case = case_dir.name
        exact = a.root / "decks" / case / "exact"
        refdir = exact if exact.is_dir() else case_dir / a.reference / "out"
        ref = load_geometry(refdir)
        runs = {}
        for d in sorted(p for p in case_dir.iterdir() if p.is_dir()):
            info = run_info(d)
            if info["status"] != "failed":
                geo = load_geometry(d / "out")
                info["distance_m"] = {lab: distance(geo, ref, lab) for lab in LABELS}
                vals = [v for v in info["distance_m"].values() if np.isfinite(v)]
                info["error_m"] = max(vals) if vals else float("nan")
            runs[d.name] = info
        table[case] = {"reference": str(refdir.relative_to(a.root)), "runs": runs}
        print(f"== {case}   reference {refdir.relative_to(a.root)}")
        print(f"{'run':12s} {'status':14s} {'solve/s':>9s} {'wall/s':>9s} {'peak/MiB':>9s}  "
              + "  ".join(f"{lab:>9s}" for lab in LABELS) + f"  {'error/m':>9s}  energy")
        for name, r in runs.items():
            dist = r.get("distance_m", {})
            print(f"{name:12s} {r['status']:14s} {r.get('solve_s') or float('nan'):9.1f} "
                  f"{r.get('wall_s', float('nan')):9.1f} {r.get('peak_rss_MiB', float('nan')):9.0f}  "
                  + "  ".join(f"{dist.get(lab, float('nan')):9.2e}" for lab in LABELS)
                  + f"  {r.get('error_m', float('nan')):9.2e}  {r.get('energy') or float('nan'):.12e}")
        print("time to target error (s), converged runs only:")
        print(f"{'family':18s}" + "".join(f"{t:>10.0e}" for t in TARGETS))
        best = {}
        for fam in dict.fromkeys(r["family"] for r in runs.values()):
            row = []
            for t in TARGETS:
                ok = [r["solve_s"] for r in runs.values() if r["family"] == fam and r["status"] == "converged"
                      and r.get("error_m", np.inf) <= t and r.get("solve_s") is not None]
                row.append(min(ok) if ok else None)
            best[fam] = row
            print(f"{fam:18s}" + "".join(f"{v:10.1f}" if v is not None else f"{'-':>10s}" for v in row))
        table[case]["time_to_target_s"] = {"targets_m": TARGETS, **best}
        plot(case, runs, a.out / f"pareto-{case}.png")
    (a.out / "pareto.json").write_text(json.dumps(table, indent=1, default=float))


def plot(case, runs, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for fam in dict.fromkeys(r["family"] for r in runs.values()):
        pts = sorted((r["solve_s"], r["error_m"]) for r in runs.values() if r["family"] == fam
                     and r["status"] == "converged" and np.isfinite(r.get("error_m", np.nan)) and r["error_m"] > 0)
        if pts:
            ax.loglog(*zip(*pts), "o-", label=fam)
    ax.set_xlabel("solve time on 8 threads (s)")
    ax.set_ylabel("largest distance from reference (m)")
    ax.set_title(case)
    ax.grid(True, which="both", alpha=0.3)
    if ax.lines:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
