"""Beam ions on the CPU and on the card (docs/markers.md): the same births, heating, pressure, current, reactions and losses.

Usage: beam.py NEUTRAL_BEAM ALPHA_ORBITS WOUT MARKERS DEVICE... writes CSV to the standard output. WOUT is wout_tokamak.nc of
examples/heating/tokamak.nml, the beam, the plasma and its atoms are those of examples/fast-orbits. ALPHA_ORBITS is built with MILCA_ENABLE_CUDA=ON, DEVICE is cpu, gpu or gpu-double, the first one is the reference.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

beam, orbits, wout = (str(Path(a).resolve()) for a in sys.argv[1:4])
markers, devices = int(sys.argv[4]), sys.argv[5:]
examples = Path(__file__).resolve().parents[2] / "examples/fast-orbits"


def table(path):
    lines = path.read_text().splitlines()
    head = {k: float(v) for k, v in re.findall(r"# (\w+),\s*(\S+?),", "\n".join(l for l in lines if l.startswith("#")))}
    body = [l for l in lines if not l.startswith("#")]
    return head, dict(zip(body[0].split(","), np.array([[float(v) for v in l.split(",")] for l in body[1:]]).T))


def totals(path, error=False, volume=None):
    """Integrals over the volume and losses. The errors of the shells are added as if they were independent."""
    head, c = table(path)
    volume = c["volume_m3"] if volume is None else volume
    add = (lambda x: np.sqrt((x**2).sum())) if error else np.sum
    out = {k: float(add(x * volume)) for k, x in c.items() if k not in ("rho_in", "rho_out", "volume_m3")}
    return out | {k: v for k, v in head.items() if k.startswith("lost_") and k not in ("lost_shine_W", "lost_beside_W")}, volume


with tempfile.TemporaryDirectory() as t:
    t = Path(t)
    (t / "wout_tokamak.nc").symlink_to(wout)
    (t / "beam.nml").write_text(re.sub(r"markers = \d+", f"markers = {markers}", (examples / "tokamak-beam.nml").read_text()))
    subprocess.run([beam, "beam.nml"], cwd=t, check=True, stdout=subprocess.DEVNULL)
    deck = (examples / "tokamak-orbits.nml").read_text()
    print("device,quantity,value,standard_error,difference_over_error")
    for device in devices:
        (t / "orbits.nml").write_text(deck.replace("&alpha", f"&alpha\n  device = '{device}'"))
        run = subprocess.run([orbits, "orbits.nml"], cwd=t, check=True, capture_output=True, text=True)
        now, volume = totals(t / "fast.csv")
        error, _ = totals(t / "errors.csv", True, volume)
        reference = now if device == devices[0] else reference
        seconds = re.findall(r"orbits +([0-9.]+) s", run.stderr)[-1]
        balance = re.findall(r"balance of energy and particles: +(\S+)", run.stderr)[-1]
        print(f"{device},orbits_s,{seconds},,\n{device},energy_balance,{balance},,")
        for k, v in now.items():
            if v:
                z = abs(v - reference[k]) / error[k] if error.get(k) else float("nan")
                print(f"{device},{k},{v:.6e},{error.get(k, 0):.1e},{z:.3f}")
        sys.stdout.flush()
