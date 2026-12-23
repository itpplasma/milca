"""Fixed-boundary VMEC++ equilibria of the inward-shifted LHD case.

Boundary: Nakamura et al., PPPL-3092 (1995), Table I, R = sum R_mn
cos(m theta - n M phi), Z = sum Z_mn sin(m theta - n M phi), M = 10. Its
Z_10 < 0 makes theta clockwise in (R, Z), so theta -> -theta is applied:
R'_(m,-n) = R_mn, Z'_(m,-n) = -Z_mn (same surface). Zero net toroidal
current on every surface, beta0 = 2 mu0 p0 / B0^2 with B0 = F / R0,
F = mu0 I_pol / (2 pi) the edge poloidal-current function (VMEC bvco) and
R0 = 3.9 m.

Profiles (s = normalised toroidal flux):
  II   p = p0 (1 - s^2)^2                                  (Eq. 3)
  III  p = p0/8 (V'(s)/V'(0))^-2 [5 (1 - s^2)^2 + 3 (1 - s)] (Eq. 4)
p_III depends on V'(s) of its own equilibrium and is iterated to a fixed
point.

usage: python3 lhd_vmecpp.py VMEC_STANDALONE PROFILE BETA0_PERCENT OUTDIR
writes OUTDIR/wout_lhd_<profile>_<beta>.nc (netCDF classic, VMEC2000 names)
and prints the achieved beta0; BETA0_PERCENT = 0 writes the vacuum field.
"""
import json
import os
import subprocess
import sys

import h5py
import netCDF4
import numpy as np

MU0 = 4e-7 * np.pi
R0 = 3.9
# Nakamura et al. (1995), Table I: m, n, R_mn, Z_mn.
TABLE_I = """
0 -3 -7.9800E-04 8.4445E-04
0 -2 4.1327E-03 -3.0926E-04
0 -1 5.1337E-04 -1.0588E-02
0 0 3.7447E+00 0.0000E+00
1 -3 2.0726E-05 5.0860E-06
1 -2 6.2691E-04 -6.4388E-04
1 -1 -3.3552E-03 -3.3914E-03
1 0 6.0354E-01 -6.0471E-01
1 1 -1.8553E-01 -1.8557E-01
1 2 3.7961E-04 -8.9118E-04
1 3 -3.5841E-04 -3.7405E-04
2 -3 -4.7804E-05 3.7281E-05
2 -2 -1.2175E-03 1.3435E-03
2 -1 2.4161E-03 -3.7336E-03
2 0 -2.9558E-03 6.8692E-03
2 1 -4.9662E-03 -1.2225E-02
2 2 3.2055E-03 4.4494E-03
2 3 3.1796E-04 -9.1183E-05
3 -3 -6.6504E-06 2.6090E-05
3 -2 -3.0066E-05 -7.4684E-05
3 -1 1.0442E-03 -8.3010E-04
3 0 2.5582E-03 3.1130E-03
3 1 9.8731E-05 -1.6454E-03
3 2 2.6068E-03 2.6006E-03
3 3 9.0982E-05 7.3865E-05
"""
SPLINE_S = np.linspace(0.0, 1.0, 41)


def deck(shape, scale):
    # Final radial grid: LHD_NS surfaces (default 99), reached by doubling.
    ns = int(os.environ.get("LHD_NS", "99"))
    ladder = [17, 49] + [n for n in (99, 199) if n < ns] + [ns]
    rbc, zbs = [], []
    for line in TABLE_I.split("\n"):
        if not line.strip():
            continue
        m, n, r, z = line.split()
        rbc.append({"m": int(m), "n": -int(n), "value": float(r)})
        zbs.append({"m": int(m), "n": -int(n), "value": -float(z)})
    return dict(
        lasym=False, nfp=10, mpol=10, ntor=6, ntheta=0, nzeta=0, ncurr=1,
        delt=0.7, nstep=200, ns_array=ladder,
        niter_array=[4000, 8000] + [30000] * (len(ladder) - 2),
        ftol_array=[1e-10, 1e-12] + [1e-14] * (len(ladder) - 2),
        phiedge=1.0, gamma=0.0, pmass_type="cubic_spline",
        am_aux_s=list(SPLINE_S), am_aux_f=list(shape), pres_scale=scale,
        piota_type="power_series", ai=[0.0], pcurr_type="power_series",
        ac=[0.0], curtor=0.0, raxis_c=[3.65] + [0.0] * 6, zaxis_s=[0.0] * 7, rbc=rbc, zbs=zbs)


def run(exe, shape, scale, work, name):
    path = os.path.join(work, name + ".json")
    with open(path, "w") as f:
        json.dump(deck(shape, scale), f, indent=1)
    # The VMEC++ build links two OpenMP runtimes.
    env = dict(os.environ, KMP_DUPLICATE_LIB_OK="TRUE")
    subprocess.run([exe, path, "8"], cwd=work, check=True, env=env,
                   stdout=subprocess.DEVNULL)
    return os.path.join(work, name + ".out.h5")


def read(out):
    with h5py.File(out) as f:
        w = f["wout"]
        ns = int(w["ns"][()])
        vp = np.abs(np.array(w["vp"]))  # half grid, vp[0] unused
        bvco = np.array(w["bvco"])
        presf = np.array(w["presf"])
    sh = (np.arange(ns) - 0.5) / (ns - 1)
    vp0 = 1.5 * vp[1] - 0.5 * vp[2]
    vprime = np.interp(SPLINE_S, np.r_[0.0, sh[1:]], np.r_[vp0, vp[1:]])
    f_edge = 1.5 * bvco[-1] - 0.5 * bvco[-2]
    return vprime / vp0, abs(f_edge), presf[0]


def write_wout(out, path):
    """The wout group of the VMEC++ HDF5 output as a VMEC2000-style netCDF
    wout file (dimensions radius, mn_mode, mn_mode_nyq)."""
    with h5py.File(out) as f, \
            netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as d:
        w = f["wout"]
        d.createDimension("radius", int(w["ns"][()]))
        d.createDimension("mn_mode", int(w["mnmax"][()]))
        d.createDimension("mn_mode_nyq", int(w["mnmax_nyq"][()]))
        for name in ["ns", "nfp", "mnmax", "mnmax_nyq", "mpol", "ntor",
                     "signgs"]:
            d.createVariable(name, "i4")[:] = int(w[name][()])
        d.createVariable("lasym__logical__", "i4")[:] = int(w["lasym"][()])
        for name in ["gamma", "volume", "Aminor_p", "Rmajor_p", "betatotal",
                     "volavgB", "b0", "wb", "betaxis", "rmax_surf",
                     "rmin_surf"]:
            d.createVariable(name, "f8")[:] = float(w[name][()])
        for name, dim in [("xm", "mn_mode"), ("xn", "mn_mode"),
                          ("xm_nyq", "mn_mode_nyq"),
                          ("xn_nyq", "mn_mode_nyq")]:
            d.createVariable(name, "f8", (dim,))[:] = np.array(w[name])
        for name in ["phi", "phipf", "phips", "iotaf", "iotas", "presf", "mass",
                     "pres", "bvco", "buco", "vp", "chi", "jcuru", "jcurv",
                     "DMerc", "DShear", "DWell", "DCurr", "DGeod"]:
            d.createVariable(name, "f8", ("radius",))[:] = np.array(w[name])
        for name in ["rmnc", "zmns", "lmns"]:
            d.createVariable(name, "f8", ("radius", "mn_mode"))[:] = \
                np.array(w[name]).T
        for name in ["bmnc", "gmnc", "bsubsmns", "bsupumnc", "bsupvmnc", "bsubumnc",
                     "bsubvmnc"]:
            d.createVariable(name, "f8", ("radius", "mn_mode_nyq"))[:] = \
                np.array(w[name]).T


def shape_of(profile, vratio):
    s = SPLINE_S
    if profile == "II":
        return (1 - s**2) ** 2
    return (5 * (1 - s**2) ** 2 + 3 * (1 - s)) / 8 / vratio**2


def main():
    exe, profile, beta_percent, outdir = sys.argv[1:5]
    beta0 = float(beta_percent) / 100
    os.makedirs(outdir, exist_ok=True)
    outdir = os.path.abspath(outdir)  # VMEC++ runs inside the work directory
    work = os.path.join(outdir, "work-" + profile + "-" + beta_percent)
    os.makedirs(work, exist_ok=True)
    vacuum = run(exe, np.ones_like(SPLINE_S), 0.0, work, "vac")
    target = os.path.join(outdir, "wout_lhd_%s_%s.nc" % (profile, beta_percent))
    if beta0 == 0:
        write_wout(vacuum, target)
        print("%s vacuum" % target)
        return
    vratio, f_edge, _ = read(vacuum)
    scale = beta0 * (f_edge / R0) ** 2 / (2 * MU0)
    for it in range(8):
        shape = shape_of(profile, vratio)
        wout = run(exe, shape, scale, work, "it%d" % it)
        new_ratio, f_edge, p0 = read(wout)
        # Fixed point in V' and in beta0 (B0 follows the edge current).
        scale *= beta0 / (2 * MU0 * p0 / (f_edge / R0) ** 2)
        change = np.max(np.abs(new_ratio - vratio))
        vratio = new_ratio
        achieved = 2 * MU0 * p0 / (f_edge / R0) ** 2
        if profile == "II" and abs(achieved / beta0 - 1) < 1e-4:
            break
        if change < 1e-5 and abs(achieved / beta0 - 1) < 1e-4:
            break
    write_wout(wout, target)
    print("%s beta0 %.6f %% (target %s), iterations %d" %
          (target, 100 * achieved, beta_percent, it + 1))


if __name__ == "__main__":
    main()
