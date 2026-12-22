"""VMEC++ equilibria of the quasi-helical interchange benchmark of Patil et al.

S. Patil et al., Phys. Plasmas 33, 113901 (2026), Sec. IV D: boundary and toroidal
flux of the quasi-helical configuration with aspect ratio 6.5 and beta 2.5 % of
Landreman, Buller and Drevlak, Phys. Plasmas 29, 082501 (2022), VMEC input from
doi:10.5281/zenodo.6810762 (CC BY 4.0), downloaded from itpplasma/milca-benchmark-data.
With s the normalised toroidal flux,

  iota(s) = -(iota0 + 0.103 (3.25 - s) (s - 0.49)^2)
  n(s) = (2.2 - 2.0 s^5) 1e20 / m^3,  T(s) = T0 (1 - 0.9999 s),  p = 2 n T

for electrons and ions together. The paper gives |iota|, the sign is that of the
input file. T0 is scaled to the given volume-averaged beta.

usage: python3 qh_vmecpp.py IOTA0 BETA_PERCENT OUTDIR
QH_NS sets the number of surfaces (default 301), QH_MPOL and QH_NTOR the harmonics
(default 10). MILCA_DATA_DIR names a local copy of the data repository.
"""
import os
import sys
import urllib.request

import numpy as np
import vmecpp
from numpy.polynomial import polynomial as P

NAME = "input.20220218-01-021_QH_A6.5_n0_2.2_T0_10_highResVmecForBestFrom020"
PATH = "benchmarks/stellarator-stability/qh/" + NAME
URL = "https://raw.githubusercontent.com/itpplasma/milca-benchmark-data/main/" + PATH
KEV = 1.602176634e-16


def deck(outdir):
    local = os.environ.get("MILCA_DATA_DIR")
    if local:
        return os.path.join(local, PATH)
    target = os.path.join(outdir, NAME)
    if not os.path.exists(target):
        urllib.request.urlretrieve(URL, target)
    return target


def solve(path, iota0, beta, ns):
    inp = vmecpp.VmecInput.from_file(path)
    inp.mpol = int(os.environ.get("QH_MPOL", "10"))
    inp.ntor = int(os.environ.get("QH_NTOR", "10"))
    density = np.array([2.2e20, 0, 0, 0, 0, -2.0e20])
    inp.pmass_type = "power_series"
    inp.am = 2 * P.polymul(density, KEV * np.array([1.0, -0.9999]))
    shear = 0.103 * P.polymul([3.25, -1.0], P.polymul([-0.49, 1.0], [-0.49, 1.0]))
    inp.ncurr, inp.piota_type = 0, "power_series"
    inp.ai = -P.polyadd([iota0], shear)

    def run(t0, surfaces):
        ladder = [k for k in (25, 51, 99, 199) if k < surfaces] + [surfaces]
        inp.pres_scale = t0
        inp.ns_array = np.array(ladder)
        inp.ftol_array = np.array([1e-12] * (len(ladder) - 1) + [1e-14])
        inp.niter_array = np.array([20000] * (len(ladder) - 1) + [60000])
        return vmecpp.run(inp, verbose=False).wout

    # T0 from 51 surfaces, where beta agrees with the final grid to 1e-3.
    t0 = 4.0 * beta
    for _ in range(3):
        t0 *= beta / (100 * run(t0, 51).betatotal)
    wout = run(t0, ns)
    got = 100 * wout.betatotal
    if abs(got / beta - 1) > 1e-3:
        sys.exit("beta %.5f %% instead of %g %%" % (got, beta))
    return wout, got, t0


def main():
    iota0, beta, outdir = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    wout, got, t0 = solve(deck(outdir), iota0, beta, int(os.environ.get("QH_NS", "301")))
    name = os.path.join(outdir, "wout_qh_%g_%g.nc" % (iota0, beta))
    wout.save(name)
    print("%s <beta> %.5f %%, T0 %.4f keV, iota %.4f to %.4f, R %.4f m, B0 %.4f T" % (
        name, got, t0, wout.iotaf[0], wout.iotaf[-1], wout.Rmajor_p, wout.b0))


if __name__ == "__main__":
    main()
