"""External kink (2, 1) of a cylinder with a resistive wall in the fluid model of M3D-C1, radial finite elements.

cylinder_wall_kink_elements.py [R0=10 TAU=100 RC=0.975 NU=1e-5 PO=1e-4 ETA=1e-7 GAMMA=1.6666667 VACUUM=1 HALO=1 MESH=8|FILE.tri]

Linear compressible resistive viscous MHD with the profiles of the M3D-C1 runs (M3DC1 commit 90226c7a, init_rwm.f90):
uniform current and B_z, pressure balancing the pinch, density and resistivity as steps of finite width, R0 in m and the
other names as in docs/stability-benchmarks.md. VACUUM is the resistivity outside the wall (eta_vac of M3D-C1), HALO the
one between plasma and wall (eta_max, by default eta_vac). Prints gamma tau_A of four calculations:
elements  variables and weak form of M3D-C1 (psi, F, f, U, omega, chi, p), quintic elements with two continuous
          derivatives on its radial mesh, no induction outside the wall. MESH: cells of 20 mm/MESH at the faces
          of the wall, or the mesh of a run.
jumps     the same, psi'', F', F'' and f'' free to jump at the faces of the wall, as the current density does.
induction the same as jumps, with the induction outside the wall.
direct    vector potential and velocity in Lagrange elements on another mesh. Independent of the other three.
"""
import sys

import numpy as np

LD, CD = np.longdouble, np.clongdouble  # the fourth derivatives of psi cost ten digits
M, A, WALL, THICK, ROUT, RHO_OUT = 2, LD(np.exp(-0.125)), LD("1.2"), LD("0.04"), LD(5), LD("0.01")
INNER, OUTER = WALL - THICK / 2, WALL + THICK / 2


def gauss(n):
    x = np.polynomial.legendre.leggauss(n)[0].astype(LD)
    for _ in range(4):
        p, q = np.ones_like(x), x
        for j in range(2, n + 1):
            p, q = q, ((2 * j - 1) * x * q - (j - 1) * p) / LD(j)
        d = n * (x * q - p) / (x * x - 1)
        x = x - q / d
    return x, 2 / ((1 - x * x) * d * d)


class Band:
    """LU factors with partial pivoting of a matrix with the half width bw."""

    def __init__(self, a, bw):
        self.a, self.bw, self.p = a.copy(), bw, []
        a, n = self.a, len(a)
        for i in range(n):
            e, c = min(n, i + bw + 1), min(n, i + 2 * bw + 1)
            j = i + int(np.argmax(np.abs(a[i:e, i])))
            self.p.append(j)
            a[[i, j], i:c] = a[[j, i], i:c]
            a[i + 1:e, i] /= a[i, i]
            a[i + 1:e, i + 1:c] -= np.outer(a[i + 1:e, i], a[i, i + 1:c])

    def solve(self, b):
        a, n, bw = self.a, len(self.a), self.bw
        x = b.astype(np.result_type(a, b))
        for i, j in enumerate(self.p):
            x[[i, j]] = x[[j, i]]
            e = min(n, i + bw + 1)
            x[i + 1:e] -= np.multiply.outer(a[i + 1:e, i], x[i])
        for i in range(n - 1, -1, -1):
            c = min(n, i + 2 * bw + 1)
            x[i] = (x[i] - np.tensordot(a[i, i + 1:c], x[i + 1:c], (0, 0))) / a[i, i]
        return x


def eigenvalue(a, b, shift):
    """Eigenvalue of a x = gamma b x next to shift."""
    row = 1 / np.abs(a).max(1)
    col = 1 / np.abs(a * row[:, None]).max(0)
    a, b = row[:, None] * a * col, row[:, None] * b * col
    i, j = np.nonzero(a)
    lu = Band(a - shift * b, int(np.abs(i - j).max()))
    v, old = np.random.default_rng(1).normal(size=len(a)) + CD(0), 0
    for _ in range(100):
        y = lu.solve(b @ v)
        j = np.argmax(np.abs(y))
        g, v = shift + v[j] / y[j], y / y[j]
        if abs(g - old) < 1e-9 * abs(g):
            return float(g.real)
        old = g
    raise RuntimeError("inverse iteration did not converge")


class Case:
    def __init__(self, r0, tau, rc, nu, po, eta, gamma, vacuum=1, halo=1):
        self.r0, self.nu, self.po, self.eta0, self.gamma = LD(r0), nu, po, eta, gamma
        self.vacuum, self.halo = vacuum, halo
        self.k, self.c = -1 / self.r0, 1 / (LD("1.1") * self.r0)  # B_theta = c r in the plasma
        self.eta_wall = WALL * THICK / (2 * tau * self.r0)
        self.step = 1 + 2 * np.log(rc / A)
        self.shift = 1.04 / (tau + 1) / self.r0

    def flux(self, r):  # normalised poloidal flux, 1 at the edge
        return np.where(r < A, (r / A) ** 2, 1 + 2 * np.log(np.maximum(r, LD("1e-12")) / A))

    def pressure(self, r):
        return self.po + np.where(r < A, (A * A - r * r) * self.c ** 2, 0)

    def density(self, r):
        return 1 + (RHO_OUT - 1) / 2 * (1 + np.tanh((self.flux(r) - LD("1.03")) / LD("0.02")))

    def resistivity(self, r):
        return self.eta0 + self.halo * (1 + np.tanh((self.flux(r) - self.step) / LD("0.03"))) / 2


def forces(add, a, b, case, r, bt, j0, p0, dp, rho, v, dv, field, curl, p):
    """Momentum and pressure equation. v, dv, field, curl: three components each of the trial functions."""
    (vr, vt, vz), (dvr, dvt, dvz), (br, bt1, _), (jr, jt, jz) = v, dv, field, curl
    im, ik, ri, one = 1j * M / r[:, None], 1j * case.k, 1 / r[:, None], np.ones_like(r)
    div = dvr + vr * ri + im * vt + ik * vz
    for w, f in ((vr, -j0[:, None] * bt1 + jt - jz * bt[:, None]), (vt, j0[:, None] * br - jr), (vz, jr * bt[:, None])):
        add(b, w, rho, w)
        add(a, w, one, f)
    add(a, div, one, p)
    for s, c in ((dvr, 2), (im * vt + vr * ri, 2), (ik * vz, 2), (dvt - vt * ri + im * vr, 1), (dvz + ik * vr, 1),
                 (im * vz + ik * vt, 1)):
        add(a, s, -c * case.nu * one, s)
    add(b, p, one, p)
    add(a, p, -dp, vr)
    add(a, p, -case.gamma * p0, div)


def segment(a, b, n):
    return [a + (b - a) * LD(j) / n for j in range(1, n + 1)]


def mesh(refinement):
    r = [LD(0)] + segment(0, LD("0.72"), 9) + segment(LD("0.72"), LD("0.82"), 3) + segment(LD("0.82"), LD("1.06"), 17)
    r += segment(LD("1.06"), LD("1.14"), 4)
    h = THICK / 2 / refinement
    for a, b in ((LD("1.14"), INNER), (INNER, OUTER)):
        x, y, s = [], [b], h
        while y[-1] - (x or [a])[-1] > 2 * s:
            x, y, s = x + [(x or [a])[-1] + s], y + [y[-1] - s], min(1.5 * s, LD("0.02"))
        r += x + y[::-1]
    while r[-1] < ROUT:
        h *= 1.35
        r.append(ROUT if ROUT - r[-1] < 1.7 * h else r[-1] + h)
    return np.array(r)


def read_mesh(name):  # radii of the vertices of a mesh of ring_mesh.py
    with open(name) as f:
        r = np.array([f.readline().split()[:2] for _ in range(int(f.readline().split()[0]))], float)
    r = np.unique(np.round(np.hypot(*r.T), 5))
    return r[np.r_[True, np.diff(r) > 1e-4]].astype(LD)


HERMITE = np.array([[1, 0, 0, -10, 15, -6], [0, 1, 0, -6, 8, -3], [0, 0, .5, -1.5, 1.5, -.5], [0, 0, 0, 10, -15, 6],
                    [0, 0, 0, -4, 7, -3], [0, 0, 0, .5, -1, .5]], LD)
U, OM, CHI, PSI, F, FF, P = range(7)


def elements(case, nodes, jumps=False, induction=False):
    n = len(nodes)
    wall_in, wall_out = (int(np.argmin(np.abs(nodes - x))) for x in (INNER, OUTER))
    free = ((PSI, 2), (F, 1), (F, 2), (FF, 2)) if jumps else ()
    nf, size, (gx, gw) = 3 * n, 21 * n + 2 * len(free), gauss(25)
    im_power = np.arange(6)

    def cell(e):
        h, t = nodes[e + 1] - nodes[e], ((gx + 1) / 2)[:, None]
        scale, r = np.tile([1, h, h * h], 2), nodes[e] + h * t[:, 0]
        basis = [f * t ** np.maximum(im_power - d, 0) @ HERMITE.T * scale / h ** d
                 for d, f in enumerate((1, im_power, im_power * (im_power - 1)))]
        return r, gw * h / 2 * r, basis, np.arange(3 * e, 3 * e + 6)

    # M3D-C1 projects flux, pressure, density and resistivity on its elements.
    mass, rhs = np.zeros((nf, nf), LD), np.zeros((nf, 4), LD)
    for e in range(n - 1):
        r, w, h, i = cell(e)
        mass[np.ix_(i, i)] += h[0].T @ (w[:, None] * h[0])
        rhs[i] += h[0].T @ (w[:, None] * np.c_[case.c * A * A / 2 * case.flux(r), case.pressure(r), case.density(r),
                                              case.resistivity(r)])
    mass[1], rhs[1] = 0, 0
    mass[1, 1] = 1
    state = Band(mass, 5).solve(rhs)

    a, b = np.zeros((size, size), CD), np.zeros((size, size), CD)
    for e in range(n - 1):
        r, w, h, i = cell(e)
        index = np.concatenate([i + v * nf for v in range(7)])
        for j, (v, d) in enumerate(free):
            if e == wall_in:
                index[6 * v + d] = 7 * nf + 2 * j
            elif e == wall_out:
                index[6 * v + d] = 7 * nf + 2 * j + 1
        ri, im, ik, one = 1 / r[:, None], 1j * M / r[:, None], 1j * case.k, np.ones_like(r)

        def d(v, order):
            z = np.zeros((len(r), 42), CD)
            z[:, 6 * v:6 * v + 6] = h[order]
            return z

        def lap(v):
            return d(v, 2) + d(v, 1) * ri + im * im * d(v, 0)

        def add(matrix, test, c, trial):
            matrix += test.conj().T @ ((w * c)[:, None] * trial)

        al, bl = np.zeros((42, 42), CD), np.zeros((42, 42), CD)
        # b = curl(psi z) - d_z grad f + F z, v = curl(U z) + omega z + grad chi
        field = im * d(PSI, 0) - ik * d(FF, 1), -d(PSI, 1) - ik * im * d(FF, 0), d(F, 0)
        curl = im * field[2] - ik * field[1], ik * field[0] - d(F, 1), -lap(PSI)
        v = im * d(U, 0) + d(CHI, 1), -d(U, 1) + im * d(CHI, 0), d(OM, 0)
        value, slope, second = (x @ state[i] for x in h)
        eta = value[:, 3] if e < wall_in else case.eta_wall * one if e < wall_out else case.vacuum * one
        er, et, ez = (eta[:, None] * x for x in curl)
        if e < wall_in:
            bt, dp = slope[:, 0], slope[:, 1]
            er, et, ez = er - v[1] + bt[:, None] * v[2], et + v[0], ez - bt[:, None] * v[0]
            dv = (im * d(U, 1) - im * ri * d(U, 0) + d(CHI, 2),
                  -d(U, 2) + im * d(CHI, 1) - im * ri * d(CHI, 0), d(OM, 1))
            forces(add, al, bl, case, r, bt, second[:, 0] + bt / r, value[:, 1], dp, value[:, 2], v, dv, field, curl,
                   d(P, 0))
        else:
            for x in (U, OM, CHI, P):
                add(al, d(x, 0), one, d(x, 0))
        # Induction, tested by curl curl(nu z) and curl(nu z)
        for test, x in ((ik * d(PSI, 1), er), (ik * im * d(PSI, 0), et), (-lap(PSI), ez), (im * d(F, 0), er),
                        (-d(F, 1), et)):
            add(al, test, -one, x)
        if e < wall_out or induction:
            add(bl, -lap(PSI), one, d(PSI, 0))
            add(bl, d(F, 0), one, d(F, 0))
        add(al, d(FF, 0), one, lap(FF) - d(F, 0))
        a[np.ix_(index, index)] += al
        b[np.ix_(index, index)] += bl

    keep = np.ones(size, bool)
    for v in range(7):
        keep[v * nf:v * nf + 2] = False
    keep[PSI * nf + 3 * (n - 1)] = keep[FF * nf + 3 * (n - 1) + 1] = False
    for v, order in ((U, 0), (U, 1), (OM, 0), (CHI, 1)):
        keep[v * nf + 3 * wall_in + order] = False
    place = np.concatenate([np.repeat(np.arange(n), 3) + v / 10 for v in range(7)]
                           + [[wall_in + 0.9, wall_out + 0.9]] * len(free))
    order = np.argsort(place, kind="stable")
    order = order[keep[order]]
    return eigenvalue(a[np.ix_(order, order)], b[np.ix_(order, order)], case.shift) * float(case.r0)


def direct(case, degree=5):
    rc = A * np.exp((case.step - 1) / 2)
    nodes = [LD(0)]
    for end, cells in ((.6, 6), (.84, 8), (A, 10), (.91, 12), (rc + .06, 20), (1.15, 4), (INNER, 8), (OUTER, 8),
                       (1.5, 6), (ROUT, 10)):
        nodes += segment(nodes[-1], LD(end), cells)
    n, (gx, gw) = len(nodes) - 1, gauss(degree + 4)
    legendre = np.polynomial.legendre
    lobatto = np.r_[-1, np.sort(legendre.Legendre.basis(degree).deriv().roots().real), 1]

    def lagrange(points):
        c = np.linalg.inv(legendre.legvander(points, len(points) - 1))
        x = gx.astype(float)
        return legendre.legvander(x, len(points) - 1) @ c, legendre.legval(x, legendre.legder(c)).T

    smooth, slope = lagrange(lobatto)
    broken = lagrange(gauss(degree)[0].astype(float))[0]
    # v_r, v_theta, v_z, A_theta, A_z continuous, A_r and p discontinuous
    continuous = (True, True, True, False, True, True, False)
    sizes = [n * degree + c for c in continuous]
    offset, local = np.cumsum([0] + sizes), np.cumsum([0] + [degree + c for c in continuous])
    a, b = np.zeros((offset[-1],) * 2, CD), np.zeros((offset[-1],) * 2, CD)
    for e in range(n):
        half = (nodes[e + 1] - nodes[e]) / 2
        r = nodes[e] + half * (gx + 1)
        w, middle, one = gw * half * r, nodes[e] + half, np.ones_like(r)
        index = np.concatenate([offset[f] + e * degree + np.arange(degree + c) for f, c in enumerate(continuous)])

        def d(f, order=0):
            z = np.zeros((len(r), local[-1]), CD)
            z[:, local[f]:local[f + 1]] = slope / half if order else smooth if continuous[f] else broken
            return z

        def add(matrix, test, c, trial):
            matrix += test.conj().T @ ((w * c)[:, None] * trial)

        al, bl = np.zeros((local[-1],) * 2, CD), np.zeros((local[-1],) * 2, CD)
        ri, im, ik = 1 / r[:, None], 1j * M / r[:, None], 1j * case.k
        v, dv, p = [d(f) for f in range(3)], [d(f, 1) for f in range(3)], d(6)
        ar, at, az = d(3), d(4), d(5)
        field = im * az - ik * at, ik * ar - d(5, 1), d(4, 1) + at * ri - im * ar
        eta = case.resistivity(r) if middle < INNER else case.eta_wall * one if middle < OUTER else case.vacuum * one
        if middle < INNER:
            inside = one * (middle < A)
            bt = np.where(r < A, case.c * r, case.c * A * A / r)
            j0 = 2 * case.c * inside
            # j x B0 by parts: curl b . w = b . curl w, here with w = B0 x velocity
            zero = np.zeros_like(p)
            forces(add, al, bl, case, r, bt, j0, case.pressure(r), -2 * case.c ** 2 * r * inside, case.density(r), v,
                   dv, field, (zero, zero, zero), p)
            x, dbt = bt[:, None], (j0 - bt / r)[:, None]
            wr, wt, wz = x * v[2] - v[1], v[0], -x * v[0]
            for test, f in ((im * wz - ik * wt, 0), (ik * wr + dbt * v[0] + x * dv[0], 1),
                            (dv[0] + wt * ri - im * wr, 2)):
                add(al, test, one, field[f])
            for test, f in ((ar, v[1] - x * v[2]), (at, -v[0]), (az, x * v[0])):
                add(al, test, 1 / eta, f)
        else:
            for f in (*v, p):
                add(al, f, one, f)
        for f in (ar, at, az):
            add(bl, f, 1 / eta, f)
        for f in field:
            add(al, f, -one, f)
        a[np.ix_(index, index)] += al
        b[np.ix_(index, index)] += bl
    wall, keep = int(np.argmin(np.abs(np.array(nodes) - INNER))) * degree, np.ones(offset[-1], bool)
    for f in (0, 1, 2, 4, 5):
        keep[offset[f]] = False
    for f in (0, 1, 2):
        keep[offset[f] + wall] = False
    keep[offset[5] - 1] = keep[offset[6] - 1] = False
    place = np.concatenate([np.arange(s) + f / 10 for f, s in enumerate(sizes)])
    order = np.argsort(place)
    order = order[keep[order]]
    return eigenvalue(a[np.ix_(order, order)], b[np.ix_(order, order)], case.shift) * float(case.r0)


if __name__ == "__main__":
    option = dict(R0="10", TAU="100", RC="0.975", NU="1e-5", PO="1e-4", ETA="1e-7", GAMMA="1.6666667", VACUUM="1", HALO="1",
                  MESH="8")
    option.update(x.split("=", 1) for x in sys.argv[1:])
    name = option.pop("MESH")
    case = Case(*map(float, option.values()))
    nodes = read_mesh(name) if name.endswith(".tri") else mesh(int(name))
    print(f"elements  {elements(case, nodes):.5e}")
    print(f"jumps     {elements(case, nodes, True):.5e}")
    print(f"induction {elements(case, nodes, True, True):.5e}")
    print(f"direct    {direct(case):.5e}")
