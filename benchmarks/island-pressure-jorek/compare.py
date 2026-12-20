"""MILCA (island_pressure output) against JOREK (postproc of run.sh).

Prints max |p_MILCA - p_JOREK|/p_MILCA(axis) on the four rays at phi = 0,
the JOREK change between the last two outputs, max |u| and |rho - 1|, and
the resonant field c21(u) = <R B_r/B_phi exp(-i(2 theta + phi))> of both
codes. JOREK's field is B = B_v + grad(Psi/F0) x B_v in its right-handed frame
(R, Z, phi), B_v the field (2) of island-heat-jorek with the same component
formulas, Psi the stored variable (model183/mod_elt_matrix_fft.f90 divides it
by F0 before the equations). Writes the p profiles to OUT.png.

usage: python3 compare.py OUT.png MILCA.txt JOREK_RUN_DIR
"""
import glob
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

R0, F, Q0, Q2, EPS = 3.0, 3.0, 1.5, 1.0, 1.0e-3
NPT = 100  # linepoints of post_cmd.py


def bvac(r, z, phi):
    """(B_R, B_phi, B_Z) of the field (2)."""
    x = r - R0
    d0 = F / (R0 * Q0) / (1 + Q2 * (x * x + z * z) / Q0)
    pr = d0 * x + EPS * (2 * x * np.cos(phi) - 2 * z * np.sin(phi))
    pz = d0 * z - EPS * (2 * z * np.cos(phi) + 2 * x * np.sin(phi))
    return pz / r, F / r, -pr / r


def read(run):
    """Rays of the last output and the stationarity pairs (two blocks)."""
    rays, pairs = [], []
    for f in sorted(glob.glob(f"{run}/postproc/exprs_along_line*.dat")):
        d = np.loadtxt(f, comments="#")  # columns R Z phi T rho Psi u
        if len(d) == 2 * NPT:
            pairs.append((d[:NPT], d[NPT:]))
        else:
            rays.append(d)
    return rays, pairs


def angles(d):
    return np.arctan2(d[-1, 1], d[-1, 0] - R0) % (2 * np.pi), d[0, 2]


def ray(rays, theta, phi):
    for d in rays:
        th, ph = angles(d)
        if abs(np.angle(np.exp(1j * (th - theta)))) < 1e-4 and abs(ph - phi) < 1e-4:
            return d
    raise KeyError((theta, phi))


def jorek_c21(rays, u):
    thetas = np.unique(np.round([angles(d)[0] for d in rays], 6))
    phis = np.unique(np.round([angles(d)[1] for d in rays], 6))
    psi = np.zeros((len(thetas), len(phis)))
    for i, th in enumerate(thetas):
        for j, ph in enumerate(phis):
            d = ray(rays, th, ph)
            psi[i, j] = np.interp(u, np.hypot(d[:, 0] - R0, d[:, 1]), d[:, 5])
    m = np.fft.fftfreq(len(thetas), 1 / len(thetas))[:, None]
    n = np.fft.fftfreq(len(phis), 1 / len(phis))[None, :]
    ps = np.fft.fft2(psi)
    dth = np.real(np.fft.ifft2(1j * m * ps)) / F
    dph = np.real(np.fft.ifft2(1j * n * ps)) / F
    tt, pp = np.meshgrid(thetas, phis, indexing="ij")
    r, z = R0 + u * np.cos(tt), u * np.sin(tt)
    br, bp, bz = bvac(r, z, pp)
    bth = -br * np.sin(tt) + bz * np.cos(tt)
    brad = br * np.cos(tt) + bz * np.sin(tt)
    # (grad(Psi/F0) x B_v).e_r in the right-handed (R, Z, phi) frame
    dbr = bp * dth / u - bth * dph / r
    w = np.exp(-1j * (2 * tt + pp))
    return np.mean(r * brad / bp * w), np.mean(r * (brad + dbr) / bp * w)


def main():
    out, mfile, run = sys.argv[1:4]
    m = np.loadtxt(mfile)
    c21 = {}
    for line in open(mfile):
        g = re.match(r"# c21 u\s+(\S+) vacuum\s+(\S+)\s+(\S+) total\s+(\S+)\s+(\S+)", line)
        if g:
            v = [float(s) for s in g.groups()]
            c21[v[0]] = complex(v[3], v[4])
    rays, pairs = read(run)
    fig, ax = plt.subplots(1, 4, figsize=(16, 4), sharey=True)
    for k in range(4):
        d = ray(rays, k * np.pi / 2, 0.0)
        uj, pj = np.hypot(d[:, 0] - R0, d[:, 1]), d[:, 3]
        ax[k].plot(m[:, 0], m[:, k + 1], label="MILCA")
        ax[k].plot(uj, pj, "--", label="JOREK")
        ax[k].set_title(f"theta = {k} pi/2, phi = 0")
        ax[k].set_xlabel("r/a")
        dev = np.max(np.abs(np.interp(m[:, 0], uj, pj) - m[:, k + 1])) / m[0, 1]
        print(f"theta = {k} pi/2: max |p_M - p_J|/p_M(axis) = {dev:.2e}")
    ax[0].set_ylabel("p = mu0 p_SI")
    ax[0].legend()
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    change = max(np.max(np.abs(b[:, 3] - a[:, 3])) for a, b in pairs) / m[0, 1]
    print(f"JOREK steps 50 -> 60: max |dp|/p_M(axis) = {change:.2e}")
    print(f"JOREK max |u| = {max(np.max(np.abs(d[:, 6])) for d in rays):.2e}, "
          f"max |rho - 1| = {max(np.max(np.abs(d[:, 4] - 1)) for d in rays):.2e}")
    for u, cm in sorted(c21.items()):
        cv, cj = jorek_c21(rays, u)
        print(f"c21 u = {u:.2f}: vacuum {cv:.4e}, MILCA {cm:.4e}, JOREK {cj:.4e}")


if __name__ == "__main__":
    main()
