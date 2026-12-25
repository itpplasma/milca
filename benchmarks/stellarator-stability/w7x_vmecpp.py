"""Fixed-boundary VMEC++ equilibrium of the W7-X low-iota high-mirror variant.

Boundary: Nuehrenberg, Phys. Plasmas 3, 2401 (1996), Table II, R = sum R_mn
cos 2 pi (m u - n v), v increasing by N_P = 5 per transit, so the VMEC
phase m theta - n N_P phi. Mass profile of its Table V, row B:
m(s) = 1e-2 (1.5 - 9 s^2 + 12 s^3 - 4.5 s^4), zero net toroidal current on
every surface, gamma = 0 in VMEC. The pressure scale is set so that the
volume-averaged beta (VMEC betatotal) equals the target.

With T: the sequence of Sec. III C, boundary (1 - T) Table II + T Table IV (standard high-mirror
variant) and mass profile of Table V, row C, without its flattening at natural resonances.

usage: python3 w7x_vmecpp.py VMEC_STANDALONE BETA_PERCENT OUTDIR [T]
"""
import json
import os
import subprocess
import sys

import h5py
import numpy as np

from lhd_vmecpp import write_wout

# Nuehrenberg (1996), Table II: m, n, R_mn, Z_mn.
TABLE_II = """
0 0 10.0 0.0
0 1 4.5368e-1 -2.2260e-1
0 2 2.4380e-2 -2.4380e-2
0 3 3.8160e-3 -3.8160e-3
1 2 -6.0420e-2 6.0420e-2
1 1 -3.3284e-1 3.3284e-1
1 0 9.1902e-1 1.2010e+0
1 -1 -4.6000e-2 -4.6000e-2
1 -2 -3.2860e-3 -3.2860e-3
2 4 -3.3920e-3 3.3920e-3
2 3 -3.6040e-3 3.3920e-3
2 2 1.0600e-1 -1.0600e-1
2 1 1.9398e-1 2.5440e-1
2 0 1.1872e-1 1.2402e-1
2 -1 2.6500e-3 2.6500e-3
3 4 2.4380e-3 -2.4380e-3
3 3 -1.3038e-2 1.3038e-2
3 2 1.2402e-2 1.2402e-2
3 1 2.1518e-2 -2.1518e-2
3 0 3.9220e-4 3.9220e-4
4 3 -5.2788e-3 5.2788e-3
4 2 -1.3250e-2 -1.3250e-2
"""
# Table IV, same columns. Z_42 is printed as -1.25e-3.
TABLE_IV = """
0 0 10.0 0.0
0 1 4.28e-1 -2.1e-1
0 2 2.3e-2 -2.3e-2
0 3 3.6e-3 -3.6e-3
1 2 -5.7e-2 5.7e-2
1 1 -3.97e-1 3.97e-1
1 0 8.67e-1 1.133
1 -1 -2.2e-2 -2.2e-2
1 -2 -3.1e-3 -3.13e-3
2 4 -3.2e-3 3.2e-3
2 3 -3.4e-3 3.2e-3
2 2 1e-1 -1e-1
2 1 1.83e-1 2.4e-1
2 0 1.12e-1 1.17e-1
2 -1 2.5e-3 2.5e-3
3 4 2.3e-3 -2.3e-3
3 3 -1.23e-2 1.23e-2
3 2 1.17e-2 1.17e-2
3 1 2.03e-2 -2.03e-2
3 0 3.7e-4 3.7e-4
4 3 -4.98e-3 4.9e-3
4 2 -1.25e-2 -1.25e-3
"""
MASS = [1.5e-2, 0.0, -9e-2, 12e-2, -4.5e-2]
MASS_C = [4.675e-2, 0.0, -11.22e-2, 11.22e-2, -4.675e-2]


def table(text):
    rows = [line.split() for line in text.strip().split("\n")]
    return {(int(m), int(n)): (float(r), float(z)) for m, n, r, z in rows}


def deck(scale, ns, t=None):
    rbc, zbs = [], []
    last = table(TABLE_IV)
    for (m, n), (r, z) in table(TABLE_II).items():
        if t is not None:
            r, z = ((1 - t) * a + t * b for a, b in zip((r, z), last[m, n]))
        rbc.append({"m": m, "n": n, "value": r})
        zbs.append({"m": m, "n": n, "value": z})
    ladder = [17, 49] + [k for k in (99, 199) if k < ns] + [ns]
    return dict(
        lasym=False, nfp=5, mpol=12, ntor=8, ntheta=0, nzeta=0, ncurr=1,
        delt=0.7, nstep=200, ns_array=ladder,
        niter_array=[4000, 8000] + [40000] * (len(ladder) - 2),
        ftol_array=[1e-10, 1e-12] + [1e-14] * (len(ladder) - 2),
        phiedge=1.0, gamma=0.0, pmass_type="power_series",
        am=MASS if t is None else MASS_C,
        pres_scale=scale, piota_type="power_series", ai=[0.0],
        pcurr_type="power_series", ac=[0.0], curtor=0.0,
        raxis_c=[10.45] + [0.0] * 8, zaxis_s=[0.0] * 9, rbc=rbc, zbs=zbs)


def run(exe, scale, work, name, ns, t):
    path = os.path.join(work, name + ".json")
    with open(path, "w") as f:
        json.dump(deck(scale, ns, t), f, indent=1)
    env = dict(os.environ, KMP_DUPLICATE_LIB_OK="TRUE")
    subprocess.run([exe, path, "8"], cwd=work, check=True, env=env,
                   stdout=subprocess.DEVNULL)
    out = os.path.join(work, name + ".out.h5")
    with h5py.File(out) as f:
        return out, float(f["wout"]["betatotal"][()])


def main():
    exe, beta_percent, outdir = sys.argv[1:4]
    t = float(sys.argv[4]) if len(sys.argv) > 4 else None
    tag = beta_percent if t is None else beta_percent + "_" + sys.argv[4]
    ns = int(os.environ.get("W7X_NS", "99"))
    target = float(beta_percent) / 100
    outdir = os.path.abspath(outdir)  # VMEC++ runs inside the work directory
    work = os.path.join(outdir, "work-w7x-" + tag)
    os.makedirs(work, exist_ok=True)
    scale = 2e4
    for it in range(6):
        out, beta = run(exe, scale, work, "it%d" % it, ns, t)
        if abs(beta / target - 1) < 1e-4:
            break
        scale *= target / beta
    path = os.path.join(outdir, "wout_w7x_%s.nc" % tag)
    write_wout(out, path)
    print("%s <beta> %.6f %%, iterations %d" % (path, 100 * beta, it + 1))


if __name__ == "__main__":
    main()
