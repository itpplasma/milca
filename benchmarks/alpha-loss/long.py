"""Alpha particles lost within 0.1 and 1 s, MILCA against other codes birth by birth (README.md).

Usage: long.py SIMPLE_BENCHMARK RUNS > long.csv. SIMPLE_BENCHMARK is a checkout of itpplasma/simple-benchmark with the
loss times of the other codes, RUNS the folder of the files 1s-*.json that its scripts/milca_run.py writes.
"""
import json
import sys
from pathlib import Path

CODES = (("simple", "Boozer, double, error 2.1e-4", "no K"), ("simple", "flux, error 2.1e-4", "K"),
         ("firm3d", "tol 1e-08 grid 48", "no K"), ("firm3d", "tol 1e-10 grid 48", "no K"),
         ("essos", "dopri8 step/4", "no K"), ("ascot5", "tolerance 1e-9", "K"), ("ascot5", "tolerance 1e-10", "K"))


def load(path):
    return json.loads(path.read_text()) if path.exists() else {}


def row(device, code, name, equations, other, mine):
    for end in (0.1, 1.0):
        # Some runs of the other codes end earlier, at their tmax.
        if end > other.get("tmax", 1.0) * (1 + 1e-6):
            continue
        pairs = [(a is not None and a <= end, b is not None and b <= end) for a, b in zip(other["t"], mine["t"])]
        only, missed = sum(a and not b for a, b in pairs), sum(b and not a for a, b in pairs)
        z = (only - missed) / max(only + missed, 1) ** 0.5
        print(device, code, name.replace(",", ""), equations, len(pairs), end, sum(a for a, _ in pairs),
              sum(b for _, b in pairs), only, missed, f"{z:.1f}", sep=",")


results, runs = Path(sys.argv[1]) / "results", Path(sys.argv[2])
print("equilibrium,code,settings,equations,births,time_s,lost_code,lost_milca,only_code,only_milca,z")
for path in sorted(runs.glob("1s-[!f]*.json")):
    device, milca = path.stem[3:], load(path)
    for code, name, equations in CODES:
        found = load(results / code / f"1s-{device}.json") | load(results / code / f"1s-converged-{device}.json")
        if name in found and equations in milca:
            row(device, code, name, equations, found[name], milca[equations])
    for equations in ("K", "no K"):
        fine = load(runs / f"1s-fine-{device}.json").get(equations + ", tolerance 1e-9")
        if fine and equations in milca:
            row(device, "milca", "tolerance 1e-9", equations, fine, milca[equations])
