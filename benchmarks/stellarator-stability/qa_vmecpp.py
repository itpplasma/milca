"""VMEC++ equilibria of the precise quasi-axisymmetric boundary at finite beta.

Boundary of Landreman and Paul, Phys. Rev. Lett. 128, 035001 (2022), from the
VMEC input LandremanPaul2021_QA of simsopt (docs/public-configurations.md,
`precise-qa`). Zero net current on every surface, p = p0 (1 - s), fixed
boundary, p0 scaled to the given volume-averaged beta.

usage: python3 qa_vmecpp.py INPUT BETA_PERCENT OUTDIR
QA_NS sets the number of surfaces (default 301).
"""
import os
import sys

import numpy as np
import vmecpp


def solve(path, beta, ns):
    inp = vmecpp.VmecInput.from_file(path)
    inp.mpol, inp.ntor = 10, 8
    inp.pmass_type, inp.am = "power_series", np.array([1.0, -1.0])
    inp.ncurr, inp.curtor = 1, 0.0
    ladder = [k for k in (25, 51, 99, 199) if k < ns] + [ns]
    inp.ns_array = np.array(ladder)
    inp.ftol_array = np.array([1e-12] * (len(ladder) - 1) + [1e-14])
    inp.niter_array = np.array([20000] * (len(ladder) - 1) + [60000])
    scale = 26.0 * beta
    for _ in range(6):
        inp.pres_scale = scale
        wout = vmecpp.run(inp, verbose=False).wout
        got = 100 * wout.betatotal
        if beta == 0 or abs(got / beta - 1) < 1e-3:
            return wout, got
        scale *= beta / got
    sys.exit("beta not reached: %.5f %%" % got)


def main():
    path, beta, outdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    wout, got = solve(path, beta, int(os.environ.get("QA_NS", "301")))
    name = os.path.join(outdir, "wout_qa_%g.nc" % beta)
    wout.save(name)
    print("%s <beta> %.5f %%, iota %.4f to %.4f" % (
        name, got, wout.iotaf[0], wout.iotaf[-1]))


if __name__ == "__main__":
    main()
