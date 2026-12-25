"""VMEC++ equilibria of the precise quasi-axisymmetric boundary at finite beta.

Boundary of Landreman and Paul, Phys. Rev. Lett. 128, 035001 (2022), from the
VMEC input LandremanPaul2021_QA of simsopt (MIT), read from its repository. Zero
net current on every surface, p = p0 (1 - s), fixed boundary, p0 scaled to the
given volume-averaged beta.

usage: python3 qa_vmecpp.py BETA_PERCENT OUTDIR
QA_NS sets the number of surfaces (default 301), QA_INPUT another VMEC input for the boundary.
"""
import os
import sys
import tempfile
import urllib.request

import numpy as np
import vmecpp

import vmecpp_ladder

COMMIT = "2344b95c82c8"
URL = ("https://raw.githubusercontent.com/hiddenSymmetries/simsopt/%s/tests/test_files/"
       "input.LandremanPaul2021_QA" % COMMIT)


def deck():
    if "QA_INPUT" in os.environ:
        return vmecpp.VmecInput.from_file(os.environ["QA_INPUT"])
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "input.qa")
        urllib.request.urlretrieve(URL, path)
        return vmecpp.VmecInput.from_file(path)


def solve(beta, ns):
    inp = deck()
    inp.mpol, inp.ntor = 10, 8
    inp.pmass_type, inp.am = "power_series", np.array([1.0, -1.0])
    inp.ncurr, inp.curtor = 1, 0.0
    scale = 26.0 * beta
    for _ in range(6):
        inp.pres_scale = scale
        wout = vmecpp_ladder.run(inp, ns)
        got = 100 * wout.betatotal
        if beta == 0 or abs(got / beta - 1) < 1e-3:
            return wout, got
        scale *= beta / got
    sys.exit("beta not reached: %.5f %%" % got)


def main():
    beta, outdir = float(sys.argv[1]), sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    wout, got = solve(beta, int(os.environ.get("QA_NS", "301")))
    name = os.path.join(outdir, "wout_qa_%g.nc" % beta)
    wout.save(name)
    print("%s <beta> %.5f %%, iota %.4f to %.4f" % (
        name, got, wout.iotaf[0], wout.iotaf[-1]))


if __name__ == "__main__":
    main()
