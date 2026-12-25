"""Island driven by an error field, with a bootstrap current: reference for the island solver of reduced MHD.

helical_island.py [HARMONICS ELEMENTS CHI]        the island of the test reduced_mhd_bootstrap (default 1 14 1e8)
helical_island.py drive W HARMONICS ELEMENTS RATIO  coefficient of the modified Rutherford equation, see drive()

Straight cylinder of radius 1 and length 2 pi R0, B0 = 1. The fields depend on r and zeta = m theta + n z/R0,
u, j and p are even and Phi is odd in zeta, harmonics 0 to N. With q(r) = q0 (1 + (r/rq)^2) of the axisymmetric
current j0 and p0 = p1 (1 - r^2):

    B.grad f = (m/r)(u_zeta f_r - u_r f_zeta) + (n/R0) f_zeta,
    B.grad Phi = eta (j - j0 + c r (p_r - p0')),    lap u = j,
    div(grad p + (chi - 1) b b.grad p) = -4 p1,     B.grad j + g_perp lap Phi = 0.

Radial finite elements of degree 4, products on points in zeta, derivatives by complex steps, Newton's method.
"""
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from numpy.polynomial import legendre


def lagrange(deg):
    x = -np.cos(np.pi * np.arange(deg + 1) / deg)
    g, w = legendre.leggauss(deg + 2)
    c = np.linalg.inv(np.vander(x, deg + 1, increasing=True))
    v = np.vander(g, deg + 1, increasing=True)
    d = np.zeros_like(v)
    d[:, 1:] = v[:, :-1] * np.arange(1, deg + 1)
    return w, v @ c, d @ c, g


class Island:
    def __init__(self, m, n, r0, q0, rq, eta, harmonics, edges, deg=4):
        self.m, self.n, self.r0, self.q0, self.rq, self.eta = m, n, r0, q0, rq, eta
        self.chi, self.gperp, self.c, self.p1 = 1.0, 1.0, 0.0, 1e-8
        w, self.val, self.der, g = lagrange(deg)
        self.h = np.diff(edges)
        self.nl, self.nh, self.nn = deg + 1, harmonics + 1, len(self.h) * deg + 1
        self.edges = edges
        nodes = (1 - np.cos(np.pi * np.arange(deg) / deg)) / 2
        self.r = np.append((edges[:-1, None] + self.h[:, None] * nodes).ravel(), edges[-1])
        self.rg = edges[:-1, None] + self.h[:, None] * (g + 1) / 2
        self.w = self.h[:, None] / 2 * w * self.rg
        self.dof = np.arange(len(self.h))[:, None] * deg + np.arange(self.nl)
        self.nz = 4 * harmonics + 4
        z, k = 2 * np.pi * np.arange(self.nz) / self.nz, np.arange(self.nh)
        cos, sin = np.cos(np.outer(z, k)), np.sin(np.outer(z, k))
        even, odd = np.stack([cos, -k * sin]), np.stack([sin, k * cos])  # value, derivative in zeta
        self.trial = np.stack([even, even, even, odd])
        self.test = np.stack([even, even, even, odd])  # rows: Ohm, Ampere, pressure, current
        t = (self.r / rq) ** 2
        self.x = np.zeros((4, self.nh, self.nn))
        self.x[0, 0] = rq**2 / (2 * r0 * q0) * np.log((1 + t) / (1 + 1 / rq**2))
        self.x[1, 0] = 2 / (r0 * q0 * (1 + t) ** 2)
        self.x[2, 0] = self.p1 * (1 - self.r**2)
        self.start = self.x.copy()
        fixed = np.zeros_like(self.x, bool)
        fixed[:, :, -1] = fixed[:, 1:, 0] = fixed[3, 0] = True
        self.free = ~fixed.ravel()

    def rows(self, f):
        """Weak rows (value, d_r, d_zeta) from u, j, p, Phi (value, d_r, d_zeta) at the points."""
        u, j, p, phi = f
        r = self.rg[:, :, None]
        k2, t = (self.m / r) ** 2, (r / self.rq) ** 2
        br, bz = self.m / r * u[2], -self.m / r * u[1] + self.n / self.r0  # B.grad = br d_r + bz d_zeta
        j0 = 2 / (self.r0 * self.q0 * (1 + t) ** 2)
        o = np.zeros(f.shape, f.dtype)
        o[0, 0] = br * phi[1] + bz * phi[2] - self.eta * (j[0] - j0 + self.c * r * (p[1] + 2 * self.p1 * r))
        o[1, 0], o[1, 1], o[1, 2] = j[0], u[1], k2 * u[2]
        q = (self.chi - 1) * (br * p[1] + bz * p[2]) / (1 + u[1] ** 2 + k2 * u[2] ** 2)
        o[2, 0], o[2, 1], o[2, 2] = -4 * self.p1, p[1] + q * br, k2 * p[2] + q * bz
        o[3, 1], o[3, 2] = -j[0] * br - self.gperp * phi[1], -j[0] * bz - self.gperp * k2 * phi[2]
        return o

    def assemble(self, x):
        local = x.reshape(4, self.nh, self.nn)[:, :, self.dof]
        scale = np.ones((3, len(self.h)))
        scale[1] = 2 / self.h
        basis = lambda t: np.stack([np.einsum("fzh,gl->fzhgl", t[:, i], b) for i, b in
                                    ((0, self.val), (0, self.der), (1, self.val))], 1)
        test, trial = basis(self.test), basis(self.trial)
        f = np.einsum("fczhgl,ce,fhel->fcegz", trial, scale, local, optimize=True)
        weight = np.broadcast_to(self.w[:, :, None] / self.nz, f.shape[2:])
        out = np.einsum("fcegz,egz,ce,fczhgl->fhel", self.rows(f), weight, scale, test, optimize=True)
        res = np.zeros((4, self.nh, self.nn))
        for a, h in np.ndindex(4, self.nh):
            np.add.at(res[a, h], self.dof, out[a, h])
        at = lambda a, h: (a * self.nh + h) * self.nn + self.dof
        i, j, v = [], [], []
        for b in range(4):
            block = 0
            for c in range(3):
                step = f.astype(complex)
                step[b, c] += 1e-30j
                block = block + np.einsum("fdegz,egz,de,e,fdzhgl,zkgn->fhelkn", self.rows(step).imag * 1e30, weight,
                                          scale, scale[c], test, trial[b, c], optimize=True)
            for a, h, k in np.ndindex(4, self.nh, self.nh):
                if block[a, h, :, :, k].any():
                    i.append(np.repeat(at(a, h)[:, :, None], self.nl, 2).ravel())
                    j.append(np.repeat(at(b, k)[:, None, :], self.nl, 1).ravel())
                    v.append(block[a, h, :, :, k].ravel())
        jac = sp.csr_matrix((np.concatenate(v), (np.concatenate(i), np.concatenate(j))), (x.size, x.size))
        return res.ravel(), jac

    def solve(self, wall):
        """Newton's method with a line search in the size of the correction. wall: u of harmonic 1 at r = 1."""
        x = self.x.copy()
        x[0, 1, -1] = wall
        x, free = x.ravel(), self.free
        size = np.maximum(np.abs(self.start).reshape(4, -1).max(1), 1e-9)[:, None]
        norm = lambda d: np.linalg.norm(d.reshape(4, -1) / size)
        for _ in range(40):
            r, jac = self.assemble(x)
            lu, dx, left = sl.splu(jac[free][:, free].tocsc()), np.zeros_like(x), np.zeros_like(x)
            dx[free] = -lu.solve(r[free])
            for a in 0.5 ** np.arange(10):
                y = x + a * dx
                left[free] = lu.solve(self.assemble(y)[0][free])
                if norm(left) < (1 - a / 2) * norm(dx) or norm(left) < 1e-9:
                    break
            x = y
            if norm(left) < 1e-7:
                self.x = x.reshape(4, self.nh, self.nn)
                return
        raise RuntimeError("Newton's method did not converge")

    def follow(self, wall, chi, factor):
        """The state at chi = g_par/g_perp, reached from an isotropic one in steps that shrink after a failure."""
        done, self.chi = 0.0, 1.0
        while done < chi:
            self.gperp = 1 / (self.eta * self.chi)
            try:
                self.solve(wall)
                done = self.chi
            except RuntimeError:
                factor = factor**0.5
                if done == 0 or factor < 1.05:
                    raise
            self.chi = min(factor * done, chi)

    def flux(self, r):
        """u of harmonic 1 at r."""
        e = np.searchsorted(self.edges, r) - 1
        nodes = self.r[self.dof[e]]
        return sum(self.x[0, 1, d] * np.prod([(r - b) / (a - b) for b in nodes if b != a])
                   for d, a in zip(self.dof[e], nodes))


def packed(count, centre, width):
    f = np.linspace(0, 1, 4001)
    c = np.append(0, np.cumsum(1 + 12 * np.exp(-(((f[1:] + f[:-1]) / 2 - centre) / width) ** 2)))
    return np.interp(np.arange(count + 1) / count * c[-1], c, f)


Q0, RQ, M, N = 2.05, 0.9, 3, 1
RS = RQ * np.sqrt(M / N / Q0 - 1)
SHEAR = 2 * (RS / RQ) ** 2 / (1 + (RS / RQ) ** 2)


def island(harmonics, elements, chi=1e8):
    state = Island(M, N, 40.0, Q0, RQ, 1e-3 / 40, harmonics, packed(elements, RS, 0.08))
    for state.c in (0.0, 4e4):
        state.x = state.start.copy()
        state.follow(2e-5, chi, 10)
        print(f"c {state.c:.0e} flux of the island {state.flux(RS):.6e}")


def drive(width, harmonics, elements, ratio):
    """The change ds of the error field s per change dc of the bootstrap current at a fixed island flux psi. With the
    solution y of the linear equation outside the island, y(rs) = 0 and y(1) = 1, -y'(rs) ds/(dc psi) is the drive of
    the bootstrap current in the modified Rutherford equation. Where the pressure is constant on the surfaces of an
    island of width w it is C rs p0'/(chi'' w), chi'' = shear n/(m R0), C = 6.340. ratio: critical width of Fitzpatrick
    1995, Eq. (27), over w."""
    from scipy.integrate import solve_ivp

    r0, eta = 10.0, 1e-3
    curve = SHEAR * N / M / r0
    chi = (np.sqrt(8 * RS * r0 / (SHEAR * N)) / (ratio * width)) ** 4
    state = Island(M, N, r0, Q0, RQ, eta / r0, harmonics, packed(elements, RS, max(1.5 * width, 0.02)))
    s0 = width**2 / 16 * curve / RS**M
    state.follow(s0, chi, 10)
    psi = state.flux(RS)
    w = 4 * np.sqrt(abs(psi) / curve)
    slope = 2 * state.p1 * RS
    x, free = state.x.ravel(), state.free
    r, jac = state.assemble(x)
    state.c = 1.0
    lu = sl.splu(jac[free][:, free].tocsc())
    wall = np.ravel_multi_index((0, 1, state.nn - 1), state.x.shape)

    def flux(load):
        change = np.zeros_like(x)
        change[free] = -lu.solve(load[free])
        change[wall] = load is by_wall
        state.x = change.reshape(state.x.shape)
        return state.flux(RS)

    by_wall = jac[:, wall].toarray().ravel()
    ds = -flux(state.assemble(x)[0] - r) / flux(by_wall)

    def outside(r, y):
        t = (r / RQ) ** 2
        dj = -8 * r / (RQ**2 * Q0 * (1 + t) ** 3)
        return [y[1], -y[1] / r + (M**2 / r**2 + M * dj / (r * (M / (Q0 * (1 + t)) - N))) * y[0]]

    y = solve_ivp(outside, (RS + 1e-6, 1), [1e-6, 1], rtol=1e-10, atol=1e-14).y[0, -1]
    print(f"w {w:.4f} chi {chi:.1e} C {-ds / (y * psi) * curve * w / (RS * slope):.4f}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["drive"]:
        drive(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]))
    else:
        island(*map(int, sys.argv[1:3] or (1, 14)), *map(float, sys.argv[3:]))
