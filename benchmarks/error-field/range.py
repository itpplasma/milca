"""Steady linear response of the rotating cylinder against the range that needs no layer model.

The range follows from the ideal outer equation alone, with Delta' and the drive D of the wall:
psi = D psi_wall/(Delta - Delta') for the layer Delta. Usage: python range.py [CELLS]
"""
import sys

import numpy as np
from scipy.integrate import solve_ivp

from cylinder import Case, equations


def outer(case, cut=1e-5):
    """Delta' and D with psi = psi_s (1 + A x log|x|) + L x at the resonance and [L] = Delta' psi_s + D psi_wall."""
    m, rs = case.m, case.resonance
    current_slope = lambda r: -8*r/case.width**2/(case.q0*(1 + (r/case.width)**2)**3)
    A = current_slope(rs)/(rs*(-2*case.q0*rs/case.width**2/m**2))

    def solve(a, b, start):
        rhs = lambda r, y: [y[1], -y[1]/r + (m/r)**2*y[0] + current_slope(r)*y[0]/(r*(1/case.q(r) - 1/m))]
        return solve_ivp(rhs, (a, b), start, rtol=1e-11, atol=1e-14, method='DOP853').y[:, -1]

    log = np.log(cut)
    f, g = solve(1e-4, rs - cut, [1e-4**m, m*1e-4**(m - 1)])
    # Value and slope of the expansion at x = -cut
    matrix = np.array([[1 - A*cut*log, -cut], [A*(log + 1), 1]])
    psi_s, slope = np.linalg.solve(matrix, [f, g])
    inner = slope/psi_s
    at_wall = lambda L: solve(rs + cut, 1, [1 + A*cut*log + L*cut, A*(log + 1) + L])[0]
    base = at_wall(0.0)
    per_slope = at_wall(1.0) - base
    return -base/per_slope - inner, 1/per_slope


if __name__ == '__main__':
    cells = int(sys.argv[1]) if len(sys.argv) > 1 else 240
    base = Case(m=3, width=0.6)
    tearing, drive = outer(base)
    print(f'# r_s {base.resonance:.4f} a, Delta\' a {tearing:.4f}, open psi/psi_wall {-drive/tearing:.4f}')
    print('# eta     nu      rotation at r_s [vA/a]  psi/open              phase of Delta  distance/radius, lag 0, 22.5 deg')
    for eta, nu in ((1e-5, 1e-5), (1e-6, 1e-6), (1e-7, 1e-7), (1e-6, 1e-9), (1e-7, 1e-10)):
        for turn in (1e-12, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3):
            case = Case(m=3, width=0.6, eta=eta, nu=nu, spin=turn/(1 - base.resonance**2)**2)
            rate, jacobian, resonant = equations(cells, case)
            zero, wall, n = np.zeros(6*cells), 1e-9, 4*cells
            y = np.zeros((6*cells, 1))
            y[:n, 0] = np.linalg.solve(jacobian(zero, 0.0)[:n, :n], -rate(zero[:, None], wall)[:n, 0])
            z = resonant(y)[0][0]/wall/(-drive/tearing)
            inside = [abs(z - np.exp(-1j*a)/(2*np.cos(a)))*2*np.cos(a) for a in (0, np.pi/8)]
            print(f'{eta:.0e}   {nu:.0e}   {turn:.0e}   {z.real:8.4f} {z.imag:+8.4f}i   '
                  f'{np.degrees(np.angle(1/z - 1)):7.1f}   {inside[0]:.3f} {inside[1]:.3f}')
