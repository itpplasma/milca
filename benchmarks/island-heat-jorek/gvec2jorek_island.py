"""Write gvec2jorek.dat for the island heat-transport benchmark (README.md).

Circular polar grid R = R0 + a s cos(theta), Z = a s sin(theta), s in [0, 1],
J = 0, P = P0 uniform and B = B_vac = grad(phi) x grad(psi_h) + F grad(phi) with
psi_h = psi0(r) + eps r^2 cos(2 theta + phi),
psi0 = F/(2 R0 q2) log(1 + q2 r^2/q0), so q ~ q0 + q2 r^2 and the 2/1 island
sits near r = 0.71. B_R = d_Z psi_h/R, B_Z = -d_R psi_h/R, B_phi = F/R.

usage: python3 gvec2jorek_island.py N_RAD N_THETA OUT
"""
import sys

import numpy as np
import sympy as sp

R0, A, F, Q0, Q2, EPS = 3.0, 1.0, 3.0, 1.5, 1.0, 1.0e-3
# Uniform background pressure [Pa]: model 183 fails (NaN) at T = 0. JOREK
# stores T_0 = mu0 P0 = 1e-6 (rho = 1).
P0 = 1.0e-6/(4e-7*3.141592653589793)


def fields():
    s, t, p = sp.symbols("s t p", real=True)
    x, z = A * s * sp.cos(t), A * s * sp.sin(t)
    rr, zz, pp = sp.symbols("R Z phi", real=True)
    r2 = (rr - R0) ** 2 + zz**2
    psi = F / (2 * R0 * Q2) * sp.log(1 + Q2 * r2 / Q0) + EPS * (
        ((rr - R0) ** 2 - zz**2) * sp.cos(pp) - 2 * (rr - R0) * zz * sp.sin(pp))
    b = [sp.diff(psi, zz) / rr, -sp.diff(psi, rr) / rr, F / rr]
    sub = {rr: R0 + x, zz: z, pp: p}
    out = {"R": R0 + x, "Z": z}
    for name, comp in zip(["B_R", "B_Z", "B_phi"], b):
        out[name] = comp.subs(sub)
    return s, t, p, out


def blocks(n_rad, n_theta):
    s, t, p, out = fields()
    sv = np.linspace(0, 1, n_rad)
    tv = 2 * np.pi * np.arange(n_theta) / n_theta
    tt, ss = np.meshgrid(tv, sv, indexing="ij")  # (n_theta, n_rad)
    res = {}
    for name, f in out.items():
        for suf, g in [("", f), ("_s", sp.diff(f, s)), ("_t", sp.diff(f, t)),
                       ("_st", sp.diff(f, s, t))]:
            fn = sp.lambdify((s, t, p), g, "numpy")
            # n <= 1 in phi: exact from four planes. JOREK sums
            # c0 + c1 cos(phi) - s1 sin(phi), modes [sin1, cos0, cos1].
            v = [np.broadcast_to(fn(ss, tt, ph), ss.shape) for ph in
                 (0, np.pi / 2, np.pi, 3 * np.pi / 2)]
            modes = np.empty((n_theta, n_rad, 3))
            modes[:, :, 0] = -(v[1] - v[3]) / 2
            modes[:, :, 1] = (v[0] + v[2]) / 2
            modes[:, :, 2] = (v[0] - v[2]) / 2
            res[name + suf] = modes
    return res


def write(path, n_rad, n_theta):
    res = blocks(n_rad, n_theta)
    zero = np.zeros((n_theta, n_rad, 3))
    order = ["R", "Z", "P", "A_R", "A_Z", "A_phi", "B_R", "B_Z", "B_phi",
             "J_R", "J_Z", "J_phi", "B_vac_R", "B_vac_Z", "B_vac_phi"]
    with open(path, "w") as f:
        f.write("## island heat-transport benchmark, circular polar grid\n")
        f.write("##<< number of grid points: 1:Ns (radial), 1:Ntheta (poloidal),1:Nzeta (toroidal)\n")
        f.write(f"{n_rad:8d} {n_theta:8d} {4:8d}\n")
        f.write("##<< global: SFLcoord,nfp,  asym, m_max, n_max, n_modes, sin_min, sin_max, cos_min, cos_max\n")
        f.write(f"{0:18d} {1:6d} {1:6d} {2:6d} {1:6d} {3:6d} {0:6d} {1:6d} {1:6d} {3:6d}\n")
        for var in order:
            src = var.replace("B_vac_", "B_")
            for suf in ["", "_s", "_t", "_st"]:
                data = res.get(src + suf, zero) if not var.startswith(("A_", "J_", "P")) else zero
                if var == "P" and suf == "":
                    data = zero.copy()
                    data[:, :, 1] = P0
                f.write(f'##<< 2D scalar variable fourier modes (1:Ntheta,1:Ns), Variable name:  "{var}{suf}"\n')
                flat = data.ravel(order="F")
                for i in range(0, flat.size, 6):
                    f.write(" ".join(f"{v:23.15E}" for v in flat[i:i + 6]) + "\n")


if __name__ == "__main__":
    write(sys.argv[3], int(sys.argv[1]), int(sys.argv[2]))
