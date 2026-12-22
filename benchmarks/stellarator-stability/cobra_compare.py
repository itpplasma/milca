#!/usr/bin/env python3
"""Local ballooning limit of MILCA against COBRAVMEC (STELLOPT, MIT licence).

usage: cobra_compare.py WOUT XCOBRA MILCA_TEST [s ...]

WOUT is a VMEC or VMEC++ file, XCOBRA the COBRAVMEC program and MILCA_TEST the
program test_stellarator_benchmarks. Both codes use 16 field lines, zeta0 = 0 and
lines of 10 helical wells, in COBRAVMEC of (2*10 - 1) pi/(2 nfp iota) to each side.
Printed is gamma^2 mu0 rho in T^2/m^2, positive when unstable, and MILCA's value with
the curvature from grad(p + B^2/2), equal to the first for exact force balance.
Needs netCDF4.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

import netCDF4
import numpy as np

WELLS, LINES = 10, 16


def complete(path):
    """Add what COBRAVMEC's reader needs and the HDF5 output of VMEC++ lacks.

    b0 and r0/a only normalise. Without version_ the pressure in Pa is taken for
    mu0 p.
    """
    n = netCDF4.Dataset(path, "a")

    def add(name, value):
        if name in n.variables:
            return
        value = np.atleast_1d(np.asarray(value, float))
        dims = ()
        if value.size > 1:
            dims = (f"fill_{value.size}",)
            if dims[0] not in n.dimensions:
                n.createDimension(dims[0], value.size)
        n.createVariable(name, "f8", dims)[...] = value if dims else value[0]

    xm, turn = n["xm"][:], n["xn"][:]/int(n["nfp"][:])
    r, z = n["rmnc"][:], n["zmns"][:]
    axis = range(int(n["ntor"][:]) + 1)
    add("raxis_cc", [r[0, (xm == 0) & (turn == k)].sum() for k in axis])
    add("zaxis_cs", [z[0, (xm == 0) & (turn == k)].sum() for k in axis])
    theta, zeta = np.meshgrid(np.linspace(0, 2*np.pi, 361), np.linspace(0, 2*np.pi, 181))
    edge = sum(r[-1, k]*np.cos(xm[k]*theta - n["xn"][k]*zeta) for k in range(len(xm)))
    add("rmax_surf", edge.max())
    add("rmin_surf", edge.min())
    p = 4e-7*np.pi*n["pres"][:]
    add("betaxis", 3*p[1] - p[2])
    add("aspect", 10.0)
    add("version_", 9.0)
    for name in ("am", "ac", "ai"):
        add(name, np.zeros(21))
        add(name + "_aux_s", np.zeros(101))
        add(name + "_aux_f", np.zeros(101))
    n.close()


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    wout, xcobra, milca = (os.path.abspath(p) for p in sys.argv[1:4])
    wanted = [float(s) for s in sys.argv[4:]] or [0.1, 0.25, 0.5, 0.75, 0.9]
    with tempfile.TemporaryDirectory() as work:
        full = os.path.join(work, "wout_case.nc")
        shutil.copyfile(wout, full)
        complete(full)
        n = netCDF4.Dataset(full)
        ns, nfp, iota = int(n["ns"][:]), int(n["nfp"][:]), n["iotaf"][:]
        p = 4e-7*np.pi*n["pres"][:]
        r0 = float(n["rmax_surf"][:] + n["rmin_surf"][:])/2
        unit = (3*p[1] - p[2])/float(n["betaxis"][:])/r0**2
        surfaces = [round(s*(ns - 1)) + 1 for s in wanted]
        lines = " ".join(str(360/LINES*i) for i in range(LINES))
        with open(os.path.join(work, "in.case"), "w") as f:
            f.write(f"case\n{WELLS} 1\nF F\n1\n0.\n{LINES}\n{lines}\n"
                    f"{len(surfaces)}\n{' '.join(map(str, surfaces))}\n")
        subprocess.run([xcobra, "in.case", "F"], cwd=work, check=True,
                       stdout=subprocess.DEVNULL)
        cobra = {}
        for line in open(os.path.join(work, "cobra_grate.case")):
            word = line.split()
            if word[0].isdigit():  # the other lines name the field line
                g = float(word[2])
                cobra.setdefault(int(word[0]), []).append(np.sign(g)*g*g*unit)
        print("     s     COBRAVMEC         MILCA   difference   from grad(p + B^2/2)")
        for j in surfaces:
            s, turns = (j - 1)/(ns - 1), (2*WELLS - 1)/(2*nfp*abs(iota[j - 1]))
            out = subprocess.run(
                [milca, "ballooning", wout, "r0=1", f"surfaces={s:.12g}",
                 f"turns={turns:.12g}", f"nalpha={LINES}", "nzeta0=1"],
                check=True, capture_output=True, text=True).stdout
            b0 = float(re.search(r"B0, r0\s+(\S+)", out)[1])
            found = re.search(r"zeta0\s+\S+\s+(\S+)\s+(\S+)", out)
            g2, balance = (float(v)*b0**2 for v in found.groups())
            ref = max(cobra[j])
            print(f"{s:6.3f} {ref:13.5e} {g2:13.5e} {100*(g2/ref - 1):9.2f} %"
                  f" {balance:15.5e} {100*(balance/ref - 1):7.2f} %")


if __name__ == "__main__":
    main()
