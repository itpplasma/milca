"""Vacuum equilibrium inside a published plasma boundary by VMEC++ (proximafusion/vmecpp, MIT).

Usage: boundary.py NAME FILE OUTDIR [FIELD_T]. FILE: VMEC input, or output of DESC (*_output.h5), whose boundary is taken.
Files: ../../configurations/fetch.py. Without net toroidal current, except for atf, whose model boundary goes with the
rotational transform 0.35 + 0.65 s of its file. Writes wout_NAME.nc.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import vmecpp

name, file, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
ladder = dict(ns_array=[17, 51], niter_array=[5000, 30000], ftol_array=[1e-9, 1e-12])


def from_desc(path):
    """R and Z = sum of cos and sin(m theta - n N phi) from products of functions of theta and phi."""
    with h5py.File(path) as f:
        family = f["_equilibria"]
        last = family[str(max(int(k) for k in family if k.isdigit()))]
        s = last["_surface"]
        periods, flux = int(s["_NFP"][()]), abs(float(last["_Psi"][()]))
        part = {c: (np.array(s[f"_{c}_lmn"]), np.array(s[f"_{c}_basis"]["_modes"])) for c in "RZ"}
    sums = {"R": {}, "Z": {}}
    for c, (values, modes) in part.items():
        for v, (_, m, n) in zip(values, modes):
            a, b = abs(m), abs(n)
            # Index < 0: sine. cos cos and cos sin give half of each helicity, sin sin with opposite signs
            first, second = {("R", False, False): (0.5, 0.5), ("R", True, True): (0.5, -0.5),
                             ("Z", True, False): (0.5, 0.5), ("Z", False, True): (-0.5, 0.5)}.get((c, m < 0, n < 0), (0, 0))
            for key, share in (((a, b), first), ((a, -b), second)):
                sums[c][key] = sums[c].get(key, 0.0) + share * v
    r, z = sums["R"], sums["Z"]
    for n in {abs(n) for m, n in [*r, *z] if m == 0}:
        r[0, n], z[0, n] = (r.pop((0, n), 0) + (r.pop((0, -n), 0) if n else 0),
                            z.pop((0, n), 0) - (z.pop((0, -n), 0) if n else 0))
    if r[1, 0] * z[1, 0] < 0:
        # theta -> -theta
        r = {(m, -n if m else n): v for (m, n), v in r.items()}
        z = {(m, -n if m else n): -v if m else v for (m, n), v in z.items()}
    mpol, ntor = max(m for m, n in r) + 3, max(abs(n) for m, n in r) + 1
    rows = {k: [dict(m=int(m), n=int(n), value=float(v)) for (m, n), v in c.items() if abs(v) > 1e-9]
            for k, c in (("rbc", r), ("zbs", z))}
    return dict(lasym=False, nfp=periods, mpol=int(mpol), ntor=int(ntor), ncurr=1, curtor=0.0, phiedge=flux, delt=0.7,
                pres_scale=0.0, am=[0.0], ac=[0.0], raxis_c=[float(r[0, 0])] + [0.0] * int(ntor),
                zaxis_s=[0.0] * int(ntor + 1), **rows, **ladder)


if file.endswith(".h5"):
    values = from_desc(file)
    if name == "atf":
        values |= dict(ncurr=0, ai=[-0.35, -0.65])
    case = vmecpp.VmecInput.model_validate(values)
else:
    case = vmecpp.VmecInput.from_file(file)
    case = case.model_copy(update=dict(pres_scale=0.0, curtor=0.0, ncurr=1, lfreeb=False)
                           | {k: np.array(v) for k, v in ladder.items()})
w = vmecpp.run(case, max_threads=8, verbose=False).wout
if len(sys.argv) > 4:
    case = case.model_copy(update=dict(phiedge=case.phiedge * float(sys.argv[4]) / float(w.volavgB)))
    w = vmecpp.run(case, max_threads=8, verbose=False).wout
print(f"{name}: R {w.Rmajor_p:.3f} m, a {w.Aminor_p:.3f} m, B {w.volavgB:.3f} T, iota {w.iotaf[0]:.3f} {w.iotaf[-1]:.3f}")
w.save(out / f"wout_{name}.nc")
