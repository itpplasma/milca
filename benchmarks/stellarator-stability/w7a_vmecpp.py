"""VMEC++ equilibria of the W7-A tearing and ballooning benchmarks of Patil et al.

S. Patil et al., Phys. Plasmas 33, 113901 (2026), Sec. IV A: five field periods, major
radius 1.99 m and a rotating ellipse with the half-axes A = 0.1178 m and B = 0.09131 m,

  R = 1.99 m + (A + B)/2 cos t + (A - B)/2 cos(t - 5 phi)
  Z =          (A + B)/2 sin t - (A - B)/2 sin(t - 5 phi).

With s the normalised toroidal flux, p(s) = pa - (pa - pb) s, and the toroidal current
inside s is 17.5 (3 s - 3 s^2 + s^3) kA. Tearing cases: pa = 1, 10, 100 Pa, pb = pa/100.
Ballooning cases: (pa, pb) = (5 kPa, 1 Pa) and (10 kPa, 100 Pa).

The paper rounds the field to 2.4 T. iota = 1/2 at s = 0.59 and beta = 2.3e-5 % at
pa = 1 Pa, also from the paper, hold at 2.35 T with the current that raises iota on axis.

usage: python3 w7a_vmecpp.py PA PB OUTDIR   (pressures in Pa)
W7A_NS sets the number of surfaces (default 301), W7A_FIELD the field in T (default 2.35).
"""
import os
import sys

import numpy as np
import vmecpp

HALF_AXES = 0.1178, 0.09131
CURTOR = -17.5e3


def solve(pa, pb, ns, field):
    mpol, ntor = 8, 6
    mean, tilt = sum(HALF_AXES) / 2, (HALF_AXES[0] - HALF_AXES[1]) / 2
    rbc, zbs = np.zeros((mpol, 2 * ntor + 1)), np.zeros((mpol, 2 * ntor + 1))
    rbc[0, ntor] = 1.99
    # VMEC phase m t - 5 n phi
    rbc[1, ntor], zbs[1, ntor] = mean, mean
    rbc[1, ntor + 1], zbs[1, ntor + 1] = tilt, -tilt
    ladder = [k for k in (25, 51, 99, 199) if k < ns] + [ns]
    inp = vmecpp.VmecInput(
        nfp=5, mpol=mpol, ntor=ntor, lasym=False, ntheta=0, nzeta=0, lfreeb=False,
        phiedge=np.pi * HALF_AXES[0] * HALF_AXES[1] * field, rbc=rbc, zbs=zbs,
        raxis_c=np.array([1.99] + [0.0] * ntor), zaxis_s=np.zeros(ntor + 1),
        ns_array=np.array(ladder), niter_array=np.array([20000] * len(ladder)),
        ftol_array=np.array([1e-12] * (len(ladder) - 1) + [1e-14]),
        pmass_type="power_series", am=np.array([1.0, pb / pa - 1.0]), pres_scale=pa, gamma=0.0,
        ncurr=1, pcurr_type="power_series", ac=np.array([1.0, -2.0, 1.0]), curtor=CURTOR,
        delt=0.7,
    )
    return vmecpp.run(inp, verbose=False).wout



def main():
    pa, pb, outdir = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    os.makedirs(outdir, exist_ok=True)
    wout = solve(pa, pb, int(os.environ.get("W7A_NS", "301")), float(os.environ.get("W7A_FIELD", "2.35")))
    name = os.path.join(outdir, "wout_w7a_%g.nc" % pa)
    wout.save(name)
    s = np.linspace(0, 1, len(wout.iotaf))
    half = np.interp(-0.5, -np.abs(wout.iotaf), s)
    print("%s <beta> %.3e %%, iota %.4f to %.4f, iota = 1/2 at s = %.4f, B0 %.4f T" % (
        name, 100 * wout.betatotal, wout.iotaf[0], wout.iotaf[-1], half, wout.b0))


if __name__ == "__main__":
    main()
