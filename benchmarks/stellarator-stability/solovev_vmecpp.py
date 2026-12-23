"""VMEC++ equilibrium of the Solov'ev torus of Fu et al., Phys. Fluids B 4, 1401 (1992), Table I.

Units of the axis radius and the vacuum field there, R B_phi = 1:
psi = psi_s/a^2 [(R^2 - 1)^2/4 + R^2 Z^2/E^2], a = 1/3, E = 2, psi_s = E a^2/(2 q0), q0 = 0.3.
On R^2 = 1 + 2 r cos t, Z = E r sin t/R the surfaces are r = const and q = q0 <R^-3>_t.
The same field is written with 1, 2 and 5 field periods.

usage: python3 solovev_vmecpp.py OUTDIR
"""
import os
import sys

import numpy as np
import vmecpp

import vmecpp_ladder

A, E, Q0 = 1 / 3, 2.0, 0.3
PSI = E * A**2 / (2 * Q0)
MPOL, NT = 16, 512
T = 2 * np.pi * np.arange(NT) / NT


def deck(nfp):
    x, w = np.polynomial.legendre.leggauss(60)
    x, w = (x + 1) / 2, w / 2

    def flux(r):  # toroidal flux over 2 pi inside r
        return sum(wk * r * E * r * xk * np.mean((1 + 2 * r * xk * np.cos(T)) ** -1.5)
                   for xk, wk in zip(x, w))

    r = A * np.sin(np.pi / 2 * np.linspace(0, 1, 81))
    s = np.array([flux(k) for k in r])
    edge = s[-1]
    s = s / edge
    iota = 1 / (Q0 * np.array([np.mean((1 + 2 * k * np.cos(T)) ** -1.5) for k in r]))
    pressure = 2 * PSI**2 / A**2 * (1 + 1 / E**2) * (1 - (r / A) ** 2) / (4e-7 * np.pi)
    fits = [np.polynomial.Polynomial.fit(s, f, 10, domain=[0, 1], window=[0, 1]).coef
            for f in (iota, pressure)]
    major = np.sqrt(1 + 2 * A * np.cos(T))
    height = E * A * np.sin(T) / major
    m = np.arange(MPOL)[:, None]
    rbc = 2 * np.mean(major * np.cos(m * T), axis=1)
    rbc[0] /= 2
    zbs = 2 * np.mean(height * np.sin(m * T), axis=1)
    return vmecpp.VmecInput(
        nfp=nfp, mpol=MPOL, ntor=0, lasym=False, ntheta=0, nzeta=0, lfreeb=False,
        phiedge=2 * np.pi * edge, rbc=rbc[:, None], zbs=zbs[:, None],
        raxis_c=np.array([1.0]), zaxis_s=np.array([0.0]),
        pmass_type="power_series", am=fits[1], pres_scale=1.0, gamma=0.0,
        ncurr=0, piota_type="power_series", ai=fits[0], delt=0.7,
        ns_array=np.array([25]), ftol_array=np.array([1e-12]), niter_array=np.array([20000]))


def main():
    os.makedirs(sys.argv[1], exist_ok=True)
    for nfp in (1, 2, 5):
        wout = vmecpp_ladder.run(deck(nfp), 301)
        wout.save(os.path.join(sys.argv[1], "wout_solovev_%d.nc" % nfp))
        print("nfp %d: R B_phi %.6f T m (1), q %.5f to %.5f (0.3 to 0.522)" % (
            nfp, wout.rbtor, 1 / wout.iotaf[0], 1 / wout.iotaf[-1]))


if __name__ == "__main__":
    main()
