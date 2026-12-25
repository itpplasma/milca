"""Pressure rays and resonant field c21 of an M3D-C1 time slice.

B = grad psi x grad phi - grad_perp f' + F grad phi of the total field
(psi, f', I of the output). M3D-C1's frame (R, phi, Z) is right-handed, so the
component formulas are B_R = -(psi_Z)/R - f'_R, B_Z = psi_R/R - f'_Z.
The fields are quintic in (R, Z) and cubic in phi on each element.

usage: python3 m3dc1.py time_NNN.h5 [...]
"""
import sys

import h5py
import numpy as np

R0 = 3.0
MI = np.array([0, 1, 0, 2, 1, 0, 3, 2, 1, 0, 4, 3, 2, 1, 0, 5, 3, 2, 1, 0])
NI = np.array([0, 0, 1, 0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 2, 3, 4, 5])


class Slice:
    def __init__(self, name):
        self.file = h5py.File(name)
        self.elements = self.file["mesh/elements"][:]
        self.time = self.file.attrs["time"]
        self.starts = np.unique(self.elements[:, 9])

    def locate(self, r, z, phi):
        phi = phi % (2 * np.pi)
        start = self.starts[self.starts <= phi + 1e-12].max()
        plane = np.flatnonzero(self.elements[:, 9] == start)
        a, b, c, t, x, y = self.elements[plane, :6].T
        xi = (r - x) * np.cos(t) + (z - y) * np.sin(t) - b
        eta = -(r - x) * np.sin(t) + (z - y) * np.cos(t)
        # barycentric coordinates in the triangle (-b,0), (a,0), (0,c), b < 0 for an obtuse one
        inside = np.minimum(eta / c, np.minimum(a - xi - a * eta / c, b + xi - b * eta / c) / (a + b))
        k = np.argmax(inside)
        if inside[k] < -1e-2:
            raise ValueError((r, z, phi))
        return plane[k], xi[k], eta[k], phi - start, t[k]

    def value(self, name, at):
        """(f, f_R, f_Z) of a field at a located point."""
        e, xi, eta, s, t = at
        coef = self.file["fields/" + name][e].reshape(4, 20)
        coef = coef[0] + s * (coef[1] + s * (coef[2] + s * coef[3]))
        f = (coef * xi**MI * eta**NI).sum()
        fx = (coef * MI * xi ** np.maximum(MI - 1, 0) * eta**NI).sum()
        fy = (coef * NI * xi**MI * eta ** np.maximum(NI - 1, 0)).sum()
        return f, fx * np.cos(t) - fy * np.sin(t), fx * np.sin(t) + fy * np.cos(t)

    def field(self, r, z, phi):
        at = self.locate(r, z, phi)
        _, pr, pz = self.value("psi", at)
        _, fr, fz = self.value("fp", at)
        return -pz / r - fr, self.value("I", at)[0] / r, pr / r - fz


def c21(s, u, nt=32, nz=12):
    total = 0
    for i in range(nt):
        th = 2 * np.pi * i / nt
        r, z = R0 + u * np.cos(th), u * np.sin(th)
        for j in range(nz):
            ph = 2 * np.pi * (j + 0.25) / nz
            br, bp, bz = s.field(r, z, ph)
            total += r * (br * np.cos(th) + bz * np.sin(th)) / bp * np.exp(-1j * (2 * th + ph))
    return total / (nt * nz)


def main():
    for name in sys.argv[1:]:
        s = Slice(name)
        c = [c21(s, u) for u in (0.65, 0.70, 0.75)]
        rays = [[s.value("P", s.locate(R0 + u * np.cos(th), u * np.sin(th), 0.0))[0]
                 for u in (0.0, 0.3, 0.6, 0.7, 0.8)] for th in np.pi / 2 * np.arange(4)]
        print(f"{name} t {s.time:.4g} |c21|/1e-4", " ".join(f"{1e4 * abs(x):.4f}" for x in c),
              "arg", " ".join(f"{np.degrees(np.angle(x)):.2f}" for x in c))
        for th, p in zip((0, 90, 180, 270), rays):
            print(f"  p at theta {th:3d}, u 0 .3 .6 .7 .8 ", " ".join(f"{x:.4e}" for x in p))


if __name__ == "__main__":
    main()
