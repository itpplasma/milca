"""2/1 O and X points and residues of JOREK's total field B = B_v + grad(Psi/F0) x B_v.

The field is evaluated in JOREK's right-handed frame (R, Z, phi_J), where the
components of B_v are those of field (2). Psi comes from the 32 x 9 rays of
post_cmd.py: cubic spline in r, Fourier series in theta and phi. Periodic
points of the two-turn map on phi = 0 are found by Newton from the vacuum
seeds of island_pressure; the residue is (2 - tr DM)/4.

usage: python3 jorek_island.py RUN_DIR
"""
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from compare import F, R0, angles, bvac, ray, read


class PsiField:
    def __init__(self, rays):
        th = np.unique(np.round([angles(d)[0] for d in rays], 6))
        ph = np.unique(np.round([angles(d)[1] for d in rays], 6))
        u = np.hypot(rays[0][:, 0] - R0, rays[0][:, 1])
        psi = np.zeros((len(u), len(th), len(ph)))
        for i, t in enumerate(th):
            for j, p in enumerate(ph):
                d = ray(rays, t, p)
                psi[:, i, j] = np.interp(u, np.hypot(d[:, 0] - R0, d[:, 1]), d[:, 5])
        # stored Psi is F0 times the Psi of the equations
        c = np.fft.fft2(psi, axes=(1, 2)) / (len(th) * len(ph) * F)
        self.m = np.fft.fftfreq(len(th), 1 / len(th))
        self.n = np.fft.fftfreq(len(ph), 1 / len(ph))
        self.spl = CubicSpline(u, c, axis=0)
        self.dspl = self.spl.derivative()

    def grad(self, r, z, phi):
        """Gradient (R, Z, phi/R components) of Psi/F0."""
        u, t = np.hypot(r - R0, z), np.arctan2(z, r - R0)
        e = np.exp(1j * (self.m[:, None] * t + self.n[None, :] * phi))
        pu = np.real(np.sum(self.dspl(u) * e))
        pt = np.real(np.sum(1j * self.m[:, None] * self.spl(u) * e))
        pp = np.real(np.sum(1j * self.n[None, :] * self.spl(u) * e))
        ct, st = np.cos(t), np.sin(t)
        return pu * ct - pt * st / u, pu * st + pt * ct / u, pp / r


def rhs(field):
    def f(phi, y):
        r, z = y
        br, bp, bz = bvac(r, z, phi)
        if field is not None:
            gr, gz, gp = field.grad(r, z, phi)
            # grad(Psi/F0) x B_v in the right-handed (R, Z, phi) frame
            br, bz, bp = (br + gz * bp - gp * bz, bz + gp * br - gr * bp,
                          bp + gr * bz - gz * br)
        return [r * br / bp, r * bz / bp]
    return f


def two_turn(field, x):
    s = solve_ivp(rhs(field), (0, 4 * np.pi), x, rtol=1e-10, atol=1e-12)
    return s.y[:, -1]


def periodic(field, seed, h=1e-5):
    x = np.array(seed, float)
    for _ in range(20):
        fx = two_turn(field, x) - x
        jac = np.column_stack([(two_turn(field, x + dx) - two_turn(field, x - dx)) / (2 * h)
                               for dx in (np.array([h, 0]), np.array([0, h]))])
        step = np.linalg.solve(jac - np.eye(2), -fx)
        x = x + step
        if np.max(np.abs(step)) < 1e-10:
            break
    return x, (2 - np.trace(jac)) / 4


def alignment(field, pressure, scale, npts=300):
    """rms(b.grad p)/rms|grad p| at random points, with the Psi of field times scale."""
    rng = np.random.default_rng(1)
    num = den = 0.0
    for u, t, ph in zip(rng.uniform(0.2, 0.9, npts), rng.uniform(0, 2 * np.pi, npts),
                        rng.uniform(0, 2 * np.pi, npts)):
        r, z = R0 + u * np.cos(t), u * np.sin(t)
        br, bp, bz = bvac(r, z, ph)
        gr, gz, gp = (scale * g for g in field.grad(r, z, ph))
        b = np.array([br + gz * bp - gp * bz, bz + gp * br - gr * bp, bp + gr * bz - gz * br])
        q = np.array(pressure.grad(r, z, ph))
        num += (b @ q / np.linalg.norm(b)) ** 2
        den += q @ q
    return np.sqrt(num / den)


def main():
    rays, _ = read(sys.argv[1])
    field = PsiField(rays)
    temps = [d.copy() for d in rays]
    for d in temps:
        d[:, 5] = d[:, 3]
    pressure = PsiField(temps)
    # JOREK's own p must lie on its field lines: this fixes the factor 1/F0.
    for scale, label in ((0, "B_v only"), (1, "Psi/F0"), (F, "Psi without 1/F0")):
        print(f"alignment {label:17s} rms(b.grad p)/rms|grad p| = "
              f"{alignment(field, pressure, scale):.3e}")
    seeds = [(3.71, 0.0), (2.29, 0.0), (2.85, 0.65), (2.85, -0.65)]
    for name, f in (("vacuum", None), ("JOREK", field)):
        for s in seeds:
            x, res = periodic(f, s)
            print(f"{name:7s} R Z {x[0]:.6f} {x[1]:.6f} u {np.hypot(x[0] - R0, x[1]):.6f} "
                  f"theta {np.arctan2(x[1], x[0] - R0):+.6f} residue {res:.4e}")


if __name__ == "__main__":
    main()
