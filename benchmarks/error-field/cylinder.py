"""Static error field that grows in time at the wall of a rotating cylinder, reduced MHD.

One helical harmonic exp(i (m theta - z/R0)) and the axisymmetric change of current and rotation that it
drives. Finite volumes in r, implicit Runge-Kutta steps. Lengths in the radius a, fields in B0, times in
a/vA. Shares nothing with MILCA. Usage: python cylinder.py [CELLS]
"""
import sys
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

R0 = 20.0
WALL_FLUX, DURATION = 5e-4, 1e5  # flux of m psi/a = 1e-3 B0 at the end


@dataclass
class Case:
    m: int = 2
    q0: float = 1.2
    width: float = 0.7
    eta: float = 1e-5
    nu: float = 1e-5
    spin: float = 4e-3

    @property
    def resonance(self):
        return self.width*np.sqrt(self.m/self.q0 - 1)

    def q(self, r):
        return self.q0*(1 + (r/self.width)**2)

    def rotation(self, r):
        return self.spin*(1 - r*r)**2


def equations(cells, case):
    """Rate of change of the state for a flux at the wall, its Jacobian, and flux and rotation at the resonance."""
    M, ETA, NU, RESONANCE, q, rotation = case.m, case.eta, case.nu, case.resonance, case.q, case.rotation
    # Cell faces, packed at the resonance. The last point is the wall.
    x = np.linspace(0, 1, 20001)
    density = 1 + 6*np.exp(-((x - RESONANCE)/0.08)**2)
    count = np.concatenate([[0], np.cumsum((density[1:] + density[:-1])/2)])
    face = np.interp(np.linspace(0, 1, cells + 1), count/count[-1], x)
    r = np.concatenate([(face[1:] + face[:-1])/2, [1.0]])
    ri, volume = r[:-1], r[:-1]*np.diff(face)

    def laplacian(m):
        a = np.zeros((cells, cells + 1))
        for i in range(cells):
            for f, j in ((face[i], i - 1), (face[i + 1], i + 1)):
                if j < 0:
                    continue
                flow = f/abs(r[j] - r[i])/volume[i]
                a[i, j] += flow
                a[i, i] -= flow
            a[i, i] -= (m/r[i])**2
        return a

    slope = np.zeros((cells, cells + 1))  # d/dr
    slope[0, :2] = np.array([-1, 1])/(r[1] - r[0])
    for i in range(1, cells):
        h, k = r[i] - r[i - 1], r[i + 1] - r[i]
        slope[i, i - 1:i + 2] = -k/(h*(h + k)), (k - h)/(h*k), h/(k*(h + k))
    divergence = np.zeros((cells, cells))  # (1/r) d/dr of a flux at the cells, 0 on the axis
    for f in range(1, cells):
        w = (face[f] - r[f - 1])/(r[f] - r[f - 1])
        for cell, sign in ((f - 1, 1), (f, -1)):
            divergence[cell, f - 1:f + 1] += sign*np.array([1 - w, w])/volume[cell]
    divergence[-1, -1] += 1/volume[-1]

    helical, mean = laplacian(M), laplacian(0)
    potential_helical, potential_mean = np.linalg.inv(helical[:, :-1]), np.linalg.inv(mean[:, :-1])
    fine = np.linspace(1e-6, 1, 200001)
    curl = lambda g: np.interp(ri, fine, np.gradient(np.gradient(fine**2*g, fine)/fine, fine))
    current_slope, vorticity_slope = curl(1/(R0*q(fine))), curl(rotation(fine))
    parallel = (M/q(ri) - 1)/R0  # B.grad/i
    column = lambda v: v[:, None]
    im = 1j*M/column(ri)
    extend = lambda v, edge: np.vstack([v, np.broadcast_to(edge, (1, v.shape[1]))])

    def split(y):
        y = y.reshape(6, cells, -1)
        return y[0] + 1j*y[1], y[2] + 1j*y[3], y[4], y[5]

    def rate(y, wall):
        # B = B0 + grad psi x z, v = z x grad phi, w = del^2 phi, j = -del^2 psi, phi = w = 0 on the wall
        psi, w, psi0, w0 = split(y)
        bend = helical@extend(psi, wall)
        j, phi, phi0 = -bend, potential_helical@w, potential_mean@w0
        j0 = -mean@extend(psi0, 0)
        along = 1j*(column(parallel) - M*(slope@extend(psi0, 0))/column(ri))
        carried = im*(column(ri*rotation(ri)) + slope@extend(phi0, 0))
        d_psi = -along*phi - carried*psi + ETA*bend
        d_w = (-carried*w + im*phi*(column(vorticity_slope) + slope@extend(w0, 0)) + along*j
               + im*psi*(column(current_slope) + slope@extend(j0, j0[-1:])) + NU*(helical@extend(w, 0)))
        mean_of = lambda a, b: 0.5*(1j*M*a*b.conj()).real
        d_psi0 = -divergence@mean_of(psi, phi) + ETA*(mean@extend(psi0, 0))
        d_w0 = divergence@(mean_of(phi, w) + mean_of(psi, j)) + NU*(mean@extend(w0, 0))
        return np.concatenate([d_psi.real, d_psi.imag, d_w.real, d_w.imag, d_psi0, d_w0])

    def jacobian(y, wall):
        h = 1e-7*max(1e-6, np.abs(y).max())
        step = h*np.eye(y.size)
        return (rate(y[:, None] + step, wall) - rate(y[:, None] - step, wall))/(2*h)

    def resonant(y):
        psi, _, _, w0 = split(y)
        turn = column(rotation(ri)) + slope@extend(potential_mean@w0, 0)/column(ri)
        at = lambda v: np.array([np.interp(RESONANCE, ri, v[:, k]) for k in range(v.shape[1])])
        return at(psi.real) + 1j*at(psi.imag), at(turn)/rotation(RESONANCE)

    return rate, jacobian, resonant


def cylinder(cells, case=Case()):
    rate, jacobian, resonant = equations(cells, case)
    wall = lambda t: WALL_FLUX*t/DURATION
    times = np.linspace(0, DURATION, 101)
    run = solve_ivp(lambda t, y: rate(y, wall(t))[:, 0], (0, DURATION), np.zeros(6*cells), method='Radau',
                    rtol=1e-5, atol=1e-10, jac=lambda t, y: jacobian(y, wall(t)), t_eval=times)
    flux, turn = resonant(run.y)
    return times, np.abs(flux), turn


if __name__ == '__main__':
    t, flux, turn = cylinder(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
    print('# time [a/vA], field m psi/a at the wall and at the resonance [B0], rotation there over the initial one')
    for k in range(0, t.size, 5):
        print(f'{t[k]:9.0f} {Case.m*WALL_FLUX*t[k]/DURATION:11.4e} {Case.m*flux[k]:11.4e} {turn[k]:8.4f}')
    k = np.argmax(turn < 0.5)
    print('# rotation at one half at', round(float(np.interp(-0.5, -turn[k-1:k+1], t[k-1:k+1]))))
