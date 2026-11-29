"""Benchmark deck from a public VMEC input: prescribed iota, gamma 0,
boundary cut to m <= 6, |n| <= 6, stellarator symmetric only.
Current-carrying or current-free decks (NCURR = 1) get the iota of a VMEC++
run of the deck as given (ns 51), fitted by a degree-7 power series in s.
Usage: python prep_vmec.py SRC OUTDIR"""
import sys, json, pathlib
import numpy as np, vmecpp
src, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
inp = vmecpp.VmecInput.from_file(src)
info = {"source": str(src)}
if inp.lasym:
    print("asymmetric, skipped"); sys.exit(3)
inp.gamma = 0.0
if inp.ncurr == 1:
    run = inp.model_copy(deep=True)
    run.gamma = 0.0
    run.ns_array = np.array([16, 51]); run.ftol_array = np.array([1e-10, 1e-13]); run.niter_array = np.array([20000, 40000])
    o = vmecpp.run(run, max_threads=8, verbose=False)
    s = np.linspace(0, 1, len(o.wout.iotaf))
    iota = np.array(o.wout.iotaf)
    c = np.polynomial.polynomial.polyfit(s, iota, 7)
    fit = np.polynomial.polynomial.polyval(s, c)
    info["iota_fit_max_err"] = float(abs(fit - iota).max())
    info["iota_axis_edge"] = [float(iota[0]), float(iota[-1])]
    info["ctor_A"] = float(o.wout.ctor)
    inp.ncurr = 0; inp.piota_type = "power_series"
    inp.pcurr_type = "power_series"; inp.ac = np.zeros(len(inp.ac)); inp.curtor = 0.0
    ai = np.zeros(len(inp.ai)) if len(inp.ai) >= 8 else np.zeros(21)
    ai[:8] = c; inp.ai = ai
inp.rbc = vmecpp.VmecInput.resize_2d_coeff(inp.rbc, min(inp.mpol, 7), min(inp.ntor, 6))
inp.zbs = vmecpp.VmecInput.resize_2d_coeff(inp.zbs, min(inp.mpol, 7), min(inp.ntor, 6))
inp.mpol, inp.ntor = min(inp.mpol, 7), min(inp.ntor, 6)
for name in ("raxis_c", "zaxis_s"):
    v = np.zeros(inp.ntor + 1); old = np.array(getattr(inp, name)); v[: min(len(old), inp.ntor + 1)] = old[: inp.ntor + 1]
    setattr(inp, name, v)
inp.ns_array = np.array([51]); inp.ftol_array = np.array([1e-12]); inp.niter_array = np.array([20000])
name = out.name
out.mkdir(parents=True, exist_ok=True)
(out / f"input.{name}").write_text(vmecpp._util.vmecpp_json_to_indata(json.loads(inp.to_json())))
(out / "prep.json").write_text(json.dumps(info, indent=1))
print(name, info)
