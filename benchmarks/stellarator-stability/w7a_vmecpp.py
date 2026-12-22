"""VMEC++ equilibria of the W7-A tearing and ballooning benchmarks of Patil et al.

S. Patil et al., Phys. Plasmas 33, 113901 (2026), Sec. IV A and IV B. Boundary, toroidal
flux and current are those of the VMEC input in the JOREK documentation (LGPL-3.0),
docs/howto/stellarator_setup.md of github.com/iterorganization/JOREK, read from there.
With s the normalised toroidal flux, p(s) = pa - (pa - pb) s and the toroidal current
inside s is 17.5 (3 s - 3 s^2 + s^3) kA. Tearing cases: pa = 1, 10, 100 Pa, pb = pa/100.
Ballooning cases: (pa, pb) = (5 kPa, 1 Pa) and (10 kPa, 100 Pa).

usage: python3 w7a_vmecpp.py PA PB OUTDIR   (pressures in Pa)
W7A_NS sets the number of surfaces (default 301).
"""
import os
import re
import sys
import tempfile
import urllib.request

import numpy as np
import vmecpp

COMMIT = "df1865c"
URL = "https://raw.githubusercontent.com/iterorganization/JOREK/%s/docs/howto/stellarator_setup.md" % COMMIT


def deck():
    with urllib.request.urlopen(URL) as page:
        text = page.read().decode()
    namelist = re.search(r"&INDATA.*?\n/\n", text, re.S)[0]
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "input.w7a")
        with open(path, "w") as f:
            f.write(namelist)
        return vmecpp.VmecInput.from_file(path)


def solve(pa, pb, ns):
    inp = deck()
    # default angle grid for the harmonics of the deck and a larger step
    inp.ntheta, inp.nzeta, inp.delt = 0, 0, 0.7
    ladder = [k for k in (25, 51, 99, 199) if k < ns] + [ns]
    inp.ns_array = np.array(ladder)
    inp.ftol_array = np.array([1e-12] * (len(ladder) - 1) + [1e-14])
    inp.niter_array = np.array([20000] * (len(ladder) - 1) + [60000])
    inp.am, inp.pres_scale = np.array([1.0, pb / pa - 1.0]), pa
    return vmecpp.run(inp, verbose=False).wout


def main():
    pa, pb, outdir = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    wout = solve(pa, pb, int(os.environ.get("W7A_NS", "301")))
    name = os.path.join(outdir, "wout_w7a_%g.nc" % pa)
    wout.save(name)
    s = np.linspace(0, 1, len(wout.iotaf))
    half = np.interp(-0.5, -np.abs(wout.iotaf), s)
    print("%s <beta> %.3e %%, iota %.4f to %.4f, |iota| = 1/2 at s = %.4f, B0 %.4f T, R %.4f m" % (
        name, 100 * wout.betatotal, wout.iotaf[0], wout.iotaf[-1], half, wout.b0, wout.Rmajor_p))


if __name__ == "__main__":
    main()
