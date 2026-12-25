"""Tearing mode of a straight cylinder from its growth to the saturated island: reference for helical_evolution.

helical_tearing.py R0 [HARMONICS ELEMENTS STEP DURATION]   default 2 12 200 16000, times in units of R0/10

Case examples/stability/helical_tearing.nml in reduced MHD: radius 1, B0 = 1, density 1, q = 1.5 (1 + (r/0.7)^4)^(1/2),
eta = 3e-4/R0, nu = eta/10, no slip at the wall. Fields, geometry and elements of helical_island.py with the vorticity
W = lap Phi and the time derivatives:

    u_t + B.grad Phi = eta (j - j0),   lap u = j,   lap Phi = W,   W_t + v.grad W = -B.grad j + nu lap W.

BDF2 with constant steps, then Newton's method for the steady island and its eigenvalues. Prints the energies per
length of the harmonic (2, 1) of B and v and the flux u of that harmonic at the resonance. The modes of
a cylinder twice as long have harmonics between those of the island.
"""
import sys

import numpy as np
import scipy.sparse.linalg as sl
from helical_island import Island, packed

M, N, Q0, RQ = 2, 1, 1.5, 0.7
RS = RQ * ((M / N / Q0) ** 2 - 1) ** 0.25


class Tearing(Island):
    def __init__(self, r0, harmonics, elements, turns=1):
        super().__init__(M / turns, N / turns, r0, Q0, RQ, 3e-4 / r0, harmonics, packed(elements, RS, 0.2))
        self.nu, self.rate, self.last = self.eta / 10, 0.0, None
        odd = self.trial[3]
        self.trial = self.test = np.stack([self.trial[0], self.trial[1], odd, odd])  # u, j, W, Phi
        f = np.linspace(0, 1, 200001)
        slope = f / (r0 * Q0 * (1 + (f / RQ) ** 4) ** 0.5)
        c = np.append(0, np.cumsum((slope[1:] + slope[:-1]) / 2 * np.diff(f)))
        self.x = np.zeros((4, self.nh, self.nn))
        self.x[0, 0] = np.interp(self.r, f, c - c[-1])
        self.x[1, 0] = self.current(self.r)
        self.size = np.array([np.abs(self.x[0]).max(), np.abs(self.x[1]).max(), 1e-3, 1e-4])[:, None]
        r = np.maximum(self.r, 1e-9)
        self.x[0, 1] = 2e-6 * np.where(r < RS, (r / RS) ** 2, (r**-2 - r**2) / (RS**-2 - RS**2))
        fixed = np.zeros_like(self.x, bool)
        fixed[:, :, -1] = fixed[:, 1:, 0] = fixed[2:, 0] = True
        fixed[2, 1:, -1] = False  # the vorticity at the wall belongs to the condition of no slip
        self.free = ~fixed.ravel()

    def current(self, r):
        return 2 / (self.r0 * Q0 * (1 + (r / RQ) ** 4) ** 1.5)

    def points(self, x):
        local = x.reshape(4, self.nh, self.nn)[:, :, self.dof]
        return [np.einsum("zh,gl,hel->egz", self.trial[f][0], self.val, local[f]) for f in (0, 2)]

    def rows(self, f):
        u, j, w, phi = f
        r = self.rg[:, :, None]
        k, k2 = self.m / r, (self.m / r) ** 2
        br, bz = k * u[2], -k * u[1] + self.n / self.r0
        o = np.zeros(f.shape, f.dtype)
        o[0, 0] = br * phi[1] + bz * phi[2] - self.eta * (j[0] - self.current(r))
        o[1, 0], o[1, 1], o[1, 2] = j[0], u[1], k2 * u[2]
        o[2, 0], o[2, 1], o[2, 2] = w[0], phi[1], k2 * phi[2]
        o[3, 0] = k * (phi[1] * w[2] - phi[2] * w[1])
        o[3, 1], o[3, 2] = -j[0] * br + self.nu * w[1], -j[0] * bz + self.nu * k2 * w[2]
        if self.rate:
            o[0, 0] += self.rate * u[0] - self.last[0]
            o[3, 0] += self.rate * w[0] - self.last[1]
        return o

    def newton(self):
        x = self.x.ravel()
        for _ in range(12):
            r, jac = self.assemble(x)
            dx = np.zeros_like(x)
            dx[self.free] = -sl.splu(jac[self.free][:, self.free].tocsc()).solve(r[self.free])
            x = x + dx
            if np.linalg.norm(dx.reshape(4, -1) / self.size) < 1e-7:
                self.x = x.reshape(4, self.nh, self.nn)
                return
        raise RuntimeError("Newton's method did not converge")

    def evolve(self, step, duration):
        old, out = None, []
        for i in range(round(duration / step)):
            now = self.points(self.x)
            self.rate = (1.5 if old else 1) / step
            self.last = [(2 * a - 0.5 * b) / step for a, b in zip(now, old)] if old else [a / step for a in now]
            old = now
            self.newton()
            out.append(((i + 1) * step, *self.energies(), self.flux(RS)))
        self.rate = 0.0
        return np.array(out)

    def energies(self):
        """Integrals of |grad u|^2/2 and |grad Phi|^2/2 of harmonic 1 over the section."""
        def energy(f):
            v = f[1, self.dof]
            return np.pi / 2 * np.einsum("eg,eg->", self.w, (self.m / self.rg * (v @ self.val.T)) ** 2
                                         + (v @ self.der.T * 2 / self.h[:, None]) ** 2)
        return energy(self.x[0]), energy(self.x[3])

    def doubled(self, elements, turn):
        """The state in a cylinder twice as long, with an O point (turn = 1) or an X point (-1) at zeta = 0."""
        long = Tearing(self.r0, 2 * self.nh - 1, elements, turns=2)
        long.x = np.zeros_like(long.x)
        long.x[:, ::2] = self.x * float(turn) ** np.arange(self.nh)[:, None]
        return long

    def eigenvalues(self, shift, count=6):
        x, free = self.x.ravel(), self.free
        jac = self.assemble(x)[1]
        self.rate, self.last = 1.0, (0, 0)
        mass = (self.assemble(x)[1] - jac)[free][:, free].tocsc()
        self.rate = 0.0
        lu = sl.splu(-jac[free][:, free].tocsc() - shift * mass)
        inverse = sl.LinearOperator(mass.shape, matvec=lambda v: lu.solve(mass @ v))
        values = shift + 1 / sl.eigs(inverse, k=count, return_eigenvectors=False)
        return values[np.argsort(-values.real)]


if __name__ == "__main__":
    r0 = float(sys.argv[1])
    harmonics, elements = map(int, sys.argv[2:4] or (2, 12))
    step, duration = (float(a) * r0 / 10 for a in (sys.argv[4:6] or (200, 16000)))
    state = Tearing(r0, harmonics, elements)
    axisymmetric = state.x.copy()
    axisymmetric[:, 1:] = 0
    state.x, start = axisymmetric, state.x
    print("linear rates", state.eigenvalues(1.5e-2 / r0)[:2])
    state.x = start
    trace = state.evolve(step, duration)
    print("time, energy in B and v, flux")
    for row in trace[:: max(1, len(trace) // 32)]:
        print("%10.0f %13.5e %13.5e %13.5e" % tuple(row))
    print("peak    %10.0f %13.5e %13.5e %13.5e" % tuple(trace[trace[:, 1].argmax()]))
    state.newton()
    print("steady  %10s %13.5e %13.5e %13.5e" % ("", *state.energies(), state.flux(RS)))
    print("rates of the steady island", state.eigenvalues(1e-3 / r0))
    for turn, name in ((1, "even about the O points"), (-1, "even about the X points")):
        print("rates in a cylinder twice as long,", name, state.doubled(elements, turn).eigenvalues(1e-2 / r0, 4))
