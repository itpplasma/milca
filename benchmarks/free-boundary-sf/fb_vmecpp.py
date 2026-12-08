"""VMEC++ free boundary on a prescribed-iota deck, exported for comparison.
Usage: python fb_vmecpp.py DECK OUT NS MPOL NTOR [--iota-from WOUT]
With --iota-from, NCURR = 1 decks get the iota of WOUT fitted by a degree-7
power series in s and NCURR = 0 (the MILCA deck is written next to OUT)."""
import argparse, json, pathlib, sys, time
import numpy as np, netCDF4, vmecpp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "flux-map-vs-vmec"))
from export_wout import export_wout
ap = argparse.ArgumentParser()
ap.add_argument("deck"); ap.add_argument("out"); ap.add_argument("ns", type=int)
ap.add_argument("mpol", type=int); ap.add_argument("ntor", type=int)
ap.add_argument("--iota-from"); ap.add_argument("--write-deck")
a = ap.parse_args()
deck = pathlib.Path(a.deck).resolve()
inp = vmecpp.VmecInput.from_file(deck)
info = {}
if a.iota_from:
    with netCDF4.Dataset(a.iota_from) as f:
        iota = np.array(f["iotaf"][:])
    s = np.linspace(0, 1, len(iota))
    c = np.polynomial.polynomial.polyfit(s, iota, 7)
    info["iota_fit_max_err"] = float(abs(np.polynomial.polynomial.polyval(s, c) - iota).max())
    inp.ncurr = 0; inp.piota_type = "power_series"
    ai = np.zeros(max(len(inp.ai), 8)); ai[:8] = c; inp.ai = ai
    inp.curtor = 0.0
if a.write_deck:
    pathlib.Path(a.write_deck).write_text(vmecpp._util.vmecpp_json_to_indata(json.loads(inp.to_json())))
inp.rbc = vmecpp.VmecInput.resize_2d_coeff(inp.rbc, a.mpol, a.ntor)
inp.zbs = vmecpp.VmecInput.resize_2d_coeff(inp.zbs, a.mpol, a.ntor)
inp.mpol, inp.ntor = a.mpol, a.ntor
for name in ("raxis_c", "zaxis_s"):
    v = np.zeros(a.ntor + 1); old = np.array(getattr(inp, name)); v[: min(len(old), a.ntor + 1)] = old[: a.ntor + 1]
    setattr(inp, name, v)
ladder = [n for n in (16, 51, 101, 151, 201) if n < a.ns] + [a.ns]
inp.ns_array = np.array(ladder); inp.ftol_array = np.full(len(ladder), 1e-13); inp.niter_array = np.full(len(ladder), 50000)
inp.mgrid_file = str(deck.parent / pathlib.Path(inp.mgrid_file).name)
out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.perf_counter()
res = vmecpp.run(inp, max_threads=8, verbose=False)
info["time_s"] = time.perf_counter() - t0
res.wout.save(str(out / "wout.nc"))
w = res.wout
info.update(volume=float(w.volume_p), wb=float(w.wb), ctor=float(w.ctor), raxis=float(w.raxis_cc[0]), ns=a.ns, mpol=a.mpol, ntor=a.ntor)
export_wout(out / "wout.nc", out)
(out / "summary_fb.json").write_text(json.dumps(info, indent=1))
print(json.dumps(info))
