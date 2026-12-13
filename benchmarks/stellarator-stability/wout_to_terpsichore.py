"""A netCDF VMEC wout file as TERPSICHORE equilibrium input (unit 18).

Layout as written by TERPSICHORE's vmecv92terps converter (Apache-2.0,
https://gitlab.epfl.ch/spc/public/terpsichore, tag 1.2): a header line, then
for every surface and every Nyquist mode (m, n nfp) the line
m, n, rmnc, zmns, gmnc and the line sigma, tau, 0, 0 (isotropic pressure:
sigma = tau = 1 for m = n = 0), and finally iota, mass, mu0 p, -Phi_s and V'
on the half grid.

usage: python3 wout_to_terpsichore.py WOUT FORT18
"""
import sys

import netCDF4
import numpy as np

MU0 = 4e-7 * np.pi


def main():
    wout, target = sys.argv[1:3]
    with netCDF4.Dataset(wout) as d:
        g = {k: np.array(d[k][:]) for k in d.variables}
    ns, nfp = int(g["ns"]), int(g["nfp"])
    xm, xn = g["xm"], g["xn"]
    xmn, xnn = g["xm_nyq"], g["xn_nyq"]
    rmnc = np.zeros((ns, len(xmn)))
    zmns = np.zeros((ns, len(xmn)))
    for k in range(len(xm)):
        at = np.nonzero((xmn == xm[k]) & (xnn == xn[k]))[0][0]
        rmnc[:, at] = g["rmnc"][:, k]
        zmns[:, at] = g["zmns"][:, k]

    def row(values):
        return " " + "".join("%22.14E" % v for v in values) + "\n"

    with open(target, "w") as f:
        f.write(" %22.12E %11.5E %11.5E %11.5E%4d%4d%4d%4d%4d%4d%4d%4d%1d\n" % (
            float(g["wb"]), float(g["gamma"]), 1.0 / nfp, 0.0, len(xmn), ns,
            int(g["mpol"]), int(g["ntor"]), len(xm), 1, 0, 0, 0))
        for j in range(ns):
            for k in range(len(xmn)):
                f.write(row([xmn[k], xnn[k], rmnc[j, k], zmns[j, k],
                             g["gmnc"][j, k]]))
                one = 1.0 if xmn[k] == 0 and xnn[k] == 0 else 0.0
                f.write(row([one, one, 0.0, 0.0]))
        values = np.column_stack([g["iotas"], g["mass"], MU0 * g["pres"],
                                  -g["phips"], g["vp"]])
        values[0] = 0
        for j in range(ns):
            f.write(row(values[j]))


if __name__ == "__main__":
    main()
