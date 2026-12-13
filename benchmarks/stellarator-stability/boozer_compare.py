"""Compare MILCA's Boozer chart with booz_xform on a VMEC wout state.

usage: python3 boozer_compare.py WOUT BOOZER_TXT [MBOZ NBOZ]

BOOZER_TXT is the table of `test_stellarator_benchmarks boozer WOUT`:
s, theta_B, zeta_B, |B| [T], sqrt(g) of (s, theta_B, zeta_B), VMEC theta,
phi. booz_xform (Hirshman's transform, MIT, hiddenSymmetries/booz_xform)
runs on the two half-grid surfaces around each s and is interpolated
linearly in s. Printed per surface:
  dB    max | |B|_MILCA - |B|_bx | / mean |B|
  dphi  max |phi_MILCA - (zeta_B - nu_bx)| [rad], the angle registration
  jac   spread of sqrt(g)_bx / sqrt(g)_MILCA over its mean, and the mean
        against 2 pi / Phi_edge (sqrt(g)_bx is that of (psi, theta_B,
        zeta_B), psi = Phi/(2 pi))
Exit status 1 when dB > 2e-3, dphi > 2e-3 or the Jacobian spread > 5e-3.
"""
import sys

import booz_xform as bx
import netCDF4
import numpy as np


def series(cmn, xm, xn, theta, zeta, sine):
    phase = np.outer(theta, xm) - np.outer(zeta, xn)
    return (np.sin(phase) if sine else np.cos(phase)) @ cmn


def load(b, wout):
    # The arrays directly: booz_xform's reader needs variables VMEC++ does
    # not write.
    with netCDF4.Dataset(wout) as nc:
        def get(name):
            return np.asarray(nc[name][()], dtype=float)
        b.asym = False
        b.nfp = int(nc["nfp"][()])
        b.mpol, b.ntor = int(nc["mpol"][()]), int(nc["ntor"][()])
        b.mnmax, b.mnmax_nyq = int(nc["mnmax"][()]), int(nc["mnmax_nyq"][()])
        b.xm, b.xn = get("xm").astype(int), get("xn").astype(int)
        b.xm_nyq, b.xn_nyq = get("xm_nyq").astype(int), get("xn_nyq").astype(int)
        b.mpol_nyq = int(b.xm_nyq.max())
        b.ntor_nyq = int(b.xn_nyq.max() // b.nfp)
        rmnc, zmns, lmns = (get(v).T for v in ("rmnc", "zmns", "lmns"))
        bmnc, bsu, bsv = (get(v).T for v in ("bmnc", "bsubumnc", "bsubvmnc"))
        zero, zero_nyq = np.zeros_like(rmnc), np.zeros_like(bmnc)
        b.init_from_vmec(int(nc["ns"][()]), get("iotas"), rmnc, zero, zero, zmns,
                         zero, lmns, bmnc, zero_nyq, bsu, zero_nyq, bsv, zero_nyq)


def main():
    wout, table = sys.argv[1], sys.argv[2]
    mboz = int(sys.argv[3]) if len(sys.argv) > 3 else 48
    nboz = int(sys.argv[4]) if len(sys.argv) > 4 else 24
    with netCDF4.Dataset(wout) as nc:
        ns = int(nc["ns"][()])
        phiedge = float(nc["phi"][-1])
    data = np.loadtxt(table)
    surfaces = np.unique(np.round(data[:, 0], 12))
    jlist = []
    for s in surfaces:
        j0 = int(np.floor(s * (ns - 1) - 0.5))
        jlist += [j0, j0 + 1]
    b = bx.Booz_xform()
    b.verbose = 0
    load(b, wout)
    b.mboz, b.nboz = mboz, nboz
    b.compute_surfs = sorted(set(jlist))
    b.run()
    sb = np.asarray(b.s_b)
    xm, xn = np.asarray(b.xm_b), np.asarray(b.xn_b)
    bmn, numn, gmn = (np.asarray(x) for x in (b.bmnc_b, b.numns_b, b.gmnc_b))
    worst = 0.0
    print("%6s %10s %10s %10s %10s" % ("s", "dB", "dphi", "jac", "jac/2pi*Phi"))
    for s in surfaces:
        rows = data[np.isclose(data[:, 0], s)]
        th, ze = rows[:, 1], rows[:, 2]
        i0 = int(np.searchsorted(sb, s)) - 1
        w = (s - sb[i0]) / (sb[i0 + 1] - sb[i0])

        def at(c, sine):
            return (1 - w) * series(c[:, i0], xm, xn, th, ze, sine) \
                + w * series(c[:, i0 + 1], xm, xn, th, ze, sine)

        bmod = at(bmn, False)
        phi = ze - at(numn, True)
        ratio = at(gmn, False) / rows[:, 4]
        db = np.max(np.abs(rows[:, 3] - bmod)) / np.mean(np.abs(bmod))
        dphi = np.max(np.abs(np.angle(np.exp(1j * (rows[:, 6] - phi)))))
        spread = (ratio.max() - ratio.min()) / abs(ratio.mean())
        norm = abs(ratio.mean()) * abs(phiedge) / (2 * np.pi)
        print("%6.3f %10.2e %10.2e %10.2e %10.6f" % (s, db, dphi, spread, norm))
        worst = max(worst, db / 2e-3, dphi / 2e-3, spread / 5e-3)
    sys.exit(0 if worst <= 1 else 1)


if __name__ == "__main__":
    main()
