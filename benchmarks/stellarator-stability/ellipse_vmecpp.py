"""VMEC++ equilibria of the free-boundary tearing benchmark of Kocbay.

S. Kocbay, No-Wall Boundary Condition for Stellarators, report IPP 2026-23 (2026), Sect. 4.2 and 4.3,
https://pure.mpg.de/rest/items/item_3738087_2/component/file_3738088/content: a torus with the major radius 10 m and
R B_phi = 6.5 T m. The boundary is a circle with the radius 1 m or an ellipse that turns with two field periods,

  R = 10 m + a cos t + d cos(t - 2 c phi),  Z = a sin t - d sin(t - 2 c phi),  a = 1 m, d = 0 or 0.1305 m.

d and the polynomial for iota = 1/q in the normalised toroidal flux are read from the vector graphics of Fig. 4.10.
The report does not print the pressure, which is zero here, nor the sense c = 1 or -1 of the rotation relative to the
current.

usage: python3 ellipse_vmecpp.py D_METRE C OUTDIR
ELLIPSE_NS sets the number of surfaces (default 199).
"""
import os
import sys

import numpy as np
import vmecpp

IOTA = [0.90417362, -0.66465675, 0.16957509, -0.03945157, 0.03810921, -0.03398092, 0.01189712]
R0, RBPHI = 10.0, 6.5


def solve(d, sense, ns, phiedge):
    mpol, ntor = (int(k) for k in os.environ.get("ELLIPSE_MODES", "8,6").split(","))
    rbc, zbs = np.zeros((mpol, 2 * ntor + 1)), np.zeros((mpol, 2 * ntor + 1))
    rbc[0, ntor] = R0
    rbc[1, ntor], zbs[1, ntor] = 1.0, 1.0
    rbc[1, ntor + sense], zbs[1, ntor + sense] = d, -d
    ladder = [k for k in (25, 51, 99) if k < ns] + [ns]
    inp = vmecpp.VmecInput(
        nfp=2, mpol=mpol, ntor=ntor, lasym=False, ntheta=0, nzeta=0, lfreeb=False, phiedge=phiedge, rbc=rbc, zbs=zbs,
        raxis_c=np.array([R0] + [0.0] * ntor), zaxis_s=np.zeros(ntor + 1),
        ns_array=np.array(ladder), niter_array=np.array([20000] * len(ladder)),
        ftol_array=np.array([1e-12] * (len(ladder) - 1) + [1e-14]),
        pmass_type="power_series", am=np.array([0.0]), pres_scale=1.0, gamma=0.0,
        ncurr=0, piota_type="power_series", ai=np.array(IOTA), delt=0.7,
    )
    return vmecpp.run(inp, verbose=False).wout


def main():
    d, sense, outdir = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    phiedge = np.pi * (1 - d**2) * RBPHI / R0
    # Without pressure the field scales with phiedge.
    phiedge *= RBPHI / abs(solve(d, sense, 25, phiedge).rbtor)
    wout = solve(d, sense, int(os.environ.get("ELLIPSE_NS", "199")), phiedge)
    name = os.path.join(outdir, "wout_ellipse_%g_%d.nc" % (d, sense))
    wout.save(name)
    print("%s R B_phi %.4f T m, iota %.4f to %.4f, toroidal current %.1f kA" % (
        name, wout.rbtor, wout.iotaf[0], wout.iotaf[-1], wout.ctor / 1e3))


if __name__ == "__main__":
    main()
