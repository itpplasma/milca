#!/usr/bin/env python3
"""Invariant surface of a field-line Hamiltonian with several harmonics.

chi = iota0 psi + iota' psi^2/2 + sum_j eps_j cos(m_j theta - n_j zeta),
surface psi = Psi(theta, zeta) with zero mean:

    F(Psi) = d_zeta Psi + d_theta [iota0 Psi + iota' Psi^2/2]
             - sum_j eps_j m_j sin(m_j theta - n_j zeta) = 0.

A coarse Fourier-Galerkin solve is certified on a fine mode set and compared
with the fine solution, which is checked by field-line tracing. Writes CSV.
"""
import argparse

import numpy as np


class Surface:
    """Fourier-Galerkin residual on coefficients c[m + M, n + N] of exp(i(m theta - n zeta))."""

    def __init__(self, iota0, shear, harmonics, M, N):
        self.iota0, self.shear, self.M, self.N = iota0, shear, M, N
        self.m, self.n = np.meshgrid(np.arange(-M, M + 1), np.arange(-N, N + 1), indexing="ij")
        self.divisor = self.m * iota0 - self.n
        self.keep = (self.m != 0) | (self.n != 0)
        self.source = np.zeros(self.m.shape, complex)
        for eps, m, n in harmonics:
            if m <= M and abs(n) <= N:
                self.source[m + M, n + N] += eps * m / 2j
                self.source[-m + M, -n + N] -= eps * m / 2j

    def product(self, a, b):
        shape = (4 * self.M + 1, 4 * self.N + 1)
        full = np.fft.ifft2(np.fft.fft2(a, shape) * np.fft.fft2(b, shape))
        return full[self.M:3 * self.M + 1, self.N:3 * self.N + 1]

    def residual(self, c):
        flux = self.divisor * c + self.m * 0.5 * self.shear * self.product(c, c)
        return (1j * flux - self.source) * self.keep

    def jacobian(self, c):
        k = np.argwhere(self.keep)
        mk, nk = k[:, 0] - self.M, k[:, 1] - self.N
        dm, dn = mk[:, None] - mk[None, :], nk[:, None] - nk[None, :]
        inside = (abs(dm) <= self.M) & (abs(dn) <= self.N)
        shifted = c[np.clip(dm + self.M, 0, 2 * self.M), np.clip(dn + self.N, 0, 2 * self.N)]
        return np.diag(1j * self.divisor[self.keep]) + 1j * mk[:, None] * self.shear * np.where(inside, shifted, 0)

    def norm(self, c):
        """Wiener norm: sum of the moduli of the Fourier coefficients."""
        return np.abs(c[self.keep]).sum()

    def newton(self, c, iterations=40, tolerance=1e-12):
        for _ in range(iterations):
            f = self.residual(c)
            size = self.norm(f)
            if size < tolerance:
                return c, True
            if not size < 1e3:
                break
            step = np.zeros(self.m.shape, complex)
            step[self.keep] = np.linalg.solve(self.jacobian(c), f[self.keep])
            c = c - step
        return c, False

    def certificate(self, c):
        """eta = |A F|, omega >= |A (J(x) - J(y))|/|x - y| with A = J(c)^-1, in the Wiener norm."""
        jac = self.jacobian(c)
        inverse = np.linalg.inv(jac)
        eta = np.abs(inverse @ self.residual(c)[self.keep]).sum()
        # J(x) - J(y) = d_theta [iota' (x - y) .], and the Wiener norm is submultiplicative
        omega = abs(self.shear) * np.abs(inverse * self.m[self.keep][None, :]).sum(0).max()
        return eta, omega, np.linalg.svd(jac, compute_uv=False)[-1]

    def trace_defect(self, c, harmonics, turns=60, steps=256):
        """Largest distance of one traced field line (RK4) from the surface."""
        k = np.argwhere(self.keep)
        mk, nk, ck = k[:, 0] - self.M, k[:, 1] - self.N, c[self.keep]

        def surface(theta, zeta):
            return np.real(np.sum(ck * np.exp(1j * (mk * theta - nk * zeta))))

        def rhs(zeta, y):
            kick = sum(eps * m * np.sin(m * y[0] - n * zeta) for eps, m, n in harmonics)
            return np.array([self.iota0 + self.shear * y[1], kick])

        y, zeta, h, worst = np.array([0.0, surface(0.0, 0.0)]), 0.0, 2 * np.pi / steps, 0.0
        for i in range(turns * steps):
            k1 = rhs(zeta, y)
            k2 = rhs(zeta + h / 2, y + h / 2 * k1)
            k3 = rhs(zeta + h / 2, y + h / 2 * k2)
            k4 = rhs(zeta + h, y + h * k3)
            y, zeta = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), zeta + h
            if i % 16 == 0:
                worst = max(worst, abs(y[1] - surface(y[0], zeta)))
        return worst


def embed(c, coarse, fine):
    out = np.zeros(fine.m.shape, complex)
    out[fine.M - coarse.M:fine.M + coarse.M + 1, fine.N - coarse.N:fine.N + coarse.N + 1] = c
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", default="field-line-toy.csv")
    args = parser.parse_args()
    shear, eps, decay = 0.3, 2e-4, 0.45
    harmonics = [(eps * np.exp(-decay * (m + abs(n))), m, n) for m in range(1, 7) for n in range(-3, 4)]
    rows = []
    for delta in (0.3, 0.2, 0.12, 0.079, 0.05, 0.03, 0.02, 0.012, 0.008, 0.006, 0.005, 0.004):
        iota0 = (2 + delta) / 5                       # delta = 5 iota0 - 2
        coarse = Surface(iota0, shear, harmonics, 4, 2)    # no m = 5 mode
        fine = Surface(iota0, shear, harmonics, 15, 6)
        candidate, _ = coarse.newton(np.zeros(coarse.m.shape, complex))
        solver_residual = coarse.norm(coarse.residual(candidate))
        candidate = embed(candidate, coarse, fine)
        reference, converged = fine.newton(np.zeros(fine.m.shape, complex))
        defect = fine.trace_defect(reference, harmonics) if converged else np.nan
        eta, omega, sigma = fine.certificate(candidate)
        h = omega * eta
        rows.append((delta, solver_residual, fine.norm(fine.residual(candidate)),
                     fine.norm(candidate - reference) if converged else np.nan, eta,
                     2 * eta / (1 + np.sqrt(1 - 4 * h)) if h <= 0.25 else np.nan, h, sigma, defect))
    np.savetxt(args.output, rows, delimiter=",", comments="",
               header="delta,solver_residual,residual,error,eta,radius,h,sigma_min,trace_defect")


if __name__ == "__main__":
    main()
