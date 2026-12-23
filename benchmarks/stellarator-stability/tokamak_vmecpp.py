"""Circular tokamak with analytic profiles as VMEC++ equilibrium and as geqdsk file with its vacuum field.

Edge (R - R0)^2 + Z^2 = 1 m^2, R B_phi = F0 there, x = psi/psi_axis, 1 on the axis and 0 on the edge:
-Delta* psi = lam (beta (R/R0)^2 + 1 - beta) (1 - (1 - x)^K) inside, lam from q on the axis.
Outside Delta* psi = 0 with continuous psi and d psi/dn: the single layer of d psi/dn carries the plasma
current and polynomials in R^2 and Z^2 the field of the coils.

usage: python3 tokamak_vmecpp.py OUTDIR
"""
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C
from numpy.polynomial import Polynomial
from scipy.special import ellipe, ellipk

R0, F0, Q0, BETA, K = 5.0, 5.0, 1.15, 0.05, 6
MU0 = 4e-7 * np.pi
N, M = 24, 32  # points over the radius, angles
NR = 2 * N - 1
COILS = 14     # degree of the field of the coils
TH = 2 * np.pi * np.arange(M) / M


def chebyshev(n):
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    d = np.outer(c, 1 / c) / (x[:, None] - x[None] + np.eye(n + 1))
    return d - np.diag(d.sum(1)), x


class Tokamak:
    """psi on r_i, TH with psi(-r, t) = psi(r, t + pi)."""

    def __init__(self):
        d, self.x = chebyshev(NR)
        r = self.x[:N]
        shift = np.roll(np.eye(M), M // 2, axis=1)
        k = np.r_[0:M // 2, -M // 2:0].astype(float)
        odd = k * (np.arange(M) != M // 2)
        f, fi = np.fft.fft(np.eye(M), axis=0), np.fft.ifft(np.eye(M), axis=0)

        def fold(a):
            return np.kron(a[:N, :N], np.eye(M)) + np.kron(a[:N, N:][:, ::-1], shift)

        dr, drr = fold(d), fold(d @ d)
        dt = np.kron(np.eye(N), (fi @ np.diag(1j * odd) @ f).real)
        dtt = np.kron(np.eye(N), (fi @ np.diag(-k**2) @ f).real)
        rr, tt = (v.ravel() for v in np.meshgrid(r, TH, indexing="ij"))
        self.R = R0 + rr * np.cos(tt)
        self.dR = np.cos(tt)[:, None] * dr - (np.sin(tt) / rr)[:, None] * dt
        self.dZ = np.sin(tt)[:, None] * dr + (np.cos(tt) / rr)[:, None] * dt
        lap = drr + dr / rr[:, None] + dtt / rr[:, None]**2 - self.dR / self.R[:, None]
        lap[:M] = 0
        lap[:M, :M] = np.eye(M)
        inverse = np.linalg.inv(lap)
        psi = 1 - rr**2
        for _ in range(400):
            s = -self.source(psi / self.axis(psi)[1])
            s[:M] = 0
            unit = inverse @ s  # for lam = 1
            xa, top, hr, hz = self.axis(unit)
            lo, hi = 1e-4, 1e4
            for _ in range(200):
                self.lam = np.sqrt(lo * hi)
                self.pa = self.lam * top
                q = self.f(1.0) / ((R0 + xa) * self.lam * np.sqrt(hr * hz))
                lo, hi = (self.lam, hi) if q > Q0 else (lo, self.lam)
            change = np.abs(self.lam * unit - psi).max() / self.pa
            psi = self.lam * unit
            if change < 1e-13:
                break
        else:
            sys.exit("no converged equilibrium")
        self.ra = R0 + xa
        self.slope = (dr @ psi)[:M]
        g = np.fft.fft(psi.reshape(N, M), axis=1) / M
        self.modes = [C.chebfit(self.x, np.r_[g[:, j], (-1)**j * g[::-1, j]].real, NR) * (2 if j else 1)
                      for j in range(M // 2)]

    def source(self, x):
        return (BETA * (self.R / R0)**2 + 1 - BETA) * (1 - (1 - x)**K)

    def f(self, x):  # R B_phi
        return np.sqrt(F0**2 + 2 * self.lam * (1 - BETA) * self.pa * (x - (1 - (1 - x)**(K + 1)) / (K + 1)))

    def p(self, x):
        return self.lam * BETA / (MU0 * R0**2) * self.pa * (x - (1 - (1 - x)**(K + 1)) / (K + 1))

    def axis(self, psi):
        """Maximum of psi on Z = 0: distance from R0, value, second derivatives."""
        def line(v):
            v = v.reshape(N, M)
            return C.chebfit(self.x, np.r_[v[:, 0], v[::-1, M // 2]], NR)
        c = line(psi)
        roots = [z.real for z in C.chebroots(C.chebder(c)) if abs(z.imag) < 1e-9 and abs(z.real) < 0.8]
        x = max(roots, key=lambda z: C.chebval(z, c))
        return (x, C.chebval(x, c), *(C.chebval(x, line(d @ (d @ psi))) for d in (self.dR, self.dZ)))

    def inside(self, R, Z):
        """psi and its derivatives in R and Z."""
        r, t = np.hypot(R - R0, Z), np.arctan2(Z, R - R0)
        v, vr, vt = (sum(a) for a in zip(*(
            (C.chebval(r, c) * np.cos(j * t), C.chebval(r, C.chebder(c)) * np.cos(j * t),
             -j * C.chebval(r, c) * np.sin(j * t)) for j, c in enumerate(self.modes))))
        r = np.maximum(r, 1e-30)
        return v, vr * np.cos(t) - vt / r * np.sin(t), vr * np.sin(t) + vt / r * np.cos(t)

    def q(self, x):
        t = 2 * np.pi * (np.arange(256) + 0.5) / 256
        d = np.full(256, 0.9 * np.sqrt(1 - x) + 1e-3)
        for _ in range(60):
            v, a, b = self.inside(self.ra + d * np.cos(t), d * np.sin(t))
            step = (v - x * self.pa) / (a * np.cos(t) + b * np.sin(t))
            d = np.clip(d - step, 1e-6, 1.2)
            if np.abs(step).max() < 1e-13:
                break
        _, a, b = self.inside(self.ra + d * np.cos(t), d * np.sin(t))
        return self.f(x) * np.mean(d / (self.ra + d * np.cos(t)) / np.abs(a * np.cos(t) + b * np.sin(t)))

    def current(self):
        return -np.mean(self.slope / (R0 + np.cos(TH))) * 2 * np.pi / MU0

    def outside(self, R, Z):
        t = 2 * np.pi * np.arange(2048) / 2048
        c = np.fft.rfft(self.slope / (R0 + np.cos(TH))) / M
        layer = -(c[0].real + 2 * sum((c[j] * np.exp(1j * j * t)).real for j in range(1, M // 2)))

        def plasma(R, Z):
            v = np.zeros_like(R)
            for a, b, w in zip(R0 + np.cos(t), np.sin(t), layer * 2 * np.pi / 2048):
                k2 = 4 * R * a / ((R + a)**2 + (Z - b)**2)
                v += w * np.sqrt(R * a / k2) * ((1 - k2 / 2) * ellipk(k2) - ellipe(k2)) / np.pi
            return v

        def coils(R, Z):
            basis = [np.ones_like(R)]
            for deg in range(0, COILS - 1, 2):
                v, c = np.zeros_like(R), 1.0
                for j in range(deg // 2 + 1):
                    e = deg - 2 * j
                    v = v + c * (R / R0)**(2 + 2 * j) * (Z / R0)**e
                    c = -c * e * (e - 1) / ((2 * j + 4) * (2 * j + 2))
                basis.append(v)
            return np.array(basis).T

        s = 2 * np.pi * (np.arange(200) + 0.5) / 200
        ring = R0 + 0.8 * np.cos(s), 0.8 * np.sin(s)
        a, b = coils(*ring), -plasma(*ring)  # on the edge psi = 0, so both cancel inside
        scale = np.abs(a).max(0)
        c = np.linalg.lstsq(a / scale, b, rcond=1e-15)[0]
        print("field of the coils: largest error over psi_axis %.1e" % (np.abs(a / scale @ c - b).max() / self.pa))
        return plasma(R, Z) + coils(R, Z) / scale @ c


def vmec(eq):
    import vmecpp

    import vmecpp_ladder
    u, w = np.polynomial.legendre.leggauss(40)
    u, w = (u + 1) / 2, w / 2
    y = np.cos(np.pi * (np.arange(33) + 0.5) / 33) / 2 + 0.5  # x = 1 - y^2
    q = C.Chebyshev.fit(y, [eq.q(1 - v * v) for v in y], 20, domain=[0, 1])
    ys = np.sin(np.pi / 2 * np.linspace(0, 1, 41))
    flux = eq.pa * np.array([np.sum(w * v * q(u * v) * 2 * u * v) for v in ys])
    s = flux / flux[-1]
    iota, p = (Polynomial.fit(s, v, 12, domain=[0, 1], window=[0, 1]).coef for v in (1 / q(ys), eq.p(1 - ys**2)))
    print("q %.6f to %.6f, toroidal flux %.6f Wb" % (q(0.0), q(1.0), 2 * np.pi * flux[-1]))
    rbc, zbs = np.zeros((10, 1)), np.zeros((10, 1))
    rbc[:2, 0], zbs[1] = (R0, 1), 1
    return vmecpp_ladder.run(vmecpp.VmecInput(
        nfp=5, mpol=10, ntor=0, lasym=False, ntheta=0, nzeta=0, lfreeb=False,
        phiedge=2 * np.pi * flux[-1], rbc=rbc, zbs=zbs, raxis_c=np.array([eq.ra]), zaxis_s=np.array([0.0]),
        pmass_type="power_series", am=p, pres_scale=1.0, gamma=0.0, ncurr=0, piota_type="power_series", ai=iota,
        delt=0.7, ns_array=np.array([25]), ftol_array=np.array([1e-12]), niter_array=np.array([20000])), 301)


def geqdsk(eq, name, nw=513, half=4.1):
    R, Z = np.meshgrid(np.linspace(R0 - half, R0 + half, nw), np.linspace(-half, half, nw))
    psi, plasma = np.zeros_like(R), np.hypot(R - R0, Z) <= 1
    psi[plasma] = eq.inside(R[plasma], Z[plasma])[0]
    psi[~plasma] = eq.outside(R[~plasma], Z[~plasma])
    x = 1 - np.linspace(0, 1, nw)
    g = eq.lam * (1 - (1 - x)**K)
    t = 2 * np.pi * np.arange(129) / 128

    def block(v):
        return "".join("%16.9e%s" % (a, "\n" if k % 5 == 4 or k == len(v) - 1 else "") for k, a in enumerate(v))

    with open(name, "w") as f:  # psi rises from the axis to the edge
        f.write("%-48s%4d%4d%4d\n" % ("circular tokamak", 0, nw, nw))
        f.write(block([2 * half, 2 * half, R0, R0 - half, 0, eq.ra, 0, -eq.pa, 0, F0 / R0,
                       eq.current(), -eq.pa, 0, eq.ra, 0, 0, 0, 0, 0, 0]))
        for v in (eq.f(x), eq.p(x), -(1 - BETA) * g, -BETA / (MU0 * R0**2) * g, -psi.ravel(), np.zeros(nw)):
            f.write(block(v))
        f.write("%5d%5d\n" % (129, 129))
        for b in (1, 1.3):  # edge and wall
            f.write(block(np.c_[R0 + b * np.cos(t), b * np.sin(t)].ravel()))


def main():
    os.makedirs(sys.argv[1], exist_ok=True)
    eq = Tokamak()
    print("current %.6e A, axis %.6f m, pressure on axis %.4e Pa" % (eq.current(), eq.ra, eq.p(1.0)))
    geqdsk(eq, os.path.join(sys.argv[1], "geqdsk"))
    wout = vmec(eq)
    print("VMEC++: current %.6e A, average beta %.3e" % (abs(wout.ctor), wout.betatotal))
    wout.save(os.path.join(sys.argv[1], "wout_tokamak.nc"))


if __name__ == "__main__":
    main()
