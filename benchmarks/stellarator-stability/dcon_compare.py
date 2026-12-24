"""Tokamaks for DCON and MILCA: vacuum matrix, wall limit and beta limit, n = 1.

usage: dcon_compare.py solovev Q0 OUT        Solov'ev torus of DCON's docs/examples
       dcon_compare.py tokamak P0 OUT        peaked current, P0 in Pa on the axis
       dcon_compare.py lopsided P0 OUT       the same, triangularity 0.45 above and 0 below
       dcon_compare.py wall solovev|tokamak|lopsided D FILE

The first two write OUT.nml for nested_equilibrium, run it ($MILCA_BUILD, default build) and
leave OUT.nc. For the tokamaks OUT.fg is the same equilibrium for DCON (eq_type="fluxgrid").
DCON builds the Solov'ev torus itself from q0 in sol.in. wall writes the wall of DCON's
ishape = 6, a = D, as wall_file of mhd_stability.
"""
import os
import subprocess
import sys

import numpy as np

MU0 = 4e-7*np.pi
TURN = 2*np.pi*np.arange(1024)/1024
SOLOVEV = dict(a=0.33, e=1.6)            # R0 = 1 m, B0 = 1 T
TOKAMAK = dict(a=0.33, e=1.6, d=0.2)     # R0 = 1 m, triangularity d
LOPSIDED = dict(a=0.33, e=1.6, d=0.225, up=0.225)  # triangularity d + up sin t
CURRENT = 3.6e5                          # A, enclosed current CURRENT (1 - (1 - s)^2)


def edge(case):
    """R, Z of the edge and their derivatives on TURN."""
    t = TURN
    if case == 'solovev':
        a, e = SOLOVEV['a'], SOLOVEV['e']
        r = np.sqrt(1 + 2*a*np.cos(t))
        z = a*e*np.sin(t)/r
        rt = -a*np.sin(t)/r
        return r, z, rt, a*e*np.cos(t)/r - z*rt/r
    shape = LOPSIDED if case == 'lopsided' else TOKAMAK
    a, e, d, up = shape['a'], shape['e'], shape['d'], shape.get('up', 0)
    u = t + (d + up*np.sin(t))*np.sin(t)
    ut = 1 + d*np.cos(t) + up*np.sin(2*t)
    return 1 + a*np.cos(u), e*a*np.sin(t), -a*np.sin(u)*ut, e*a*np.cos(t)


def harmonics(r, z, mpol):
    """Coefficients of cos and sin of R, then of Z."""
    out = []
    for x in (r, z):
        c = np.fft.rfft(x)[:mpol + 1]*2/x.size
        c[0] /= 2
        out += [c.real, -c.imag]
    return out


def solve(case, name, phiedge, profiles, mpol):
    rbc, rbs, zbc, zbs = harmonics(*edge(case)[:2], mpol)
    text = [f'&nested_input\n  nfp = 8, mpol = {mpol}, ntor = 0, phiedge = {phiedge:.15g},']
    text += [f'  rbc(0,{m}) = {rbc[m]:.15g}, zbs(0,{m}) = {zbs[m]:.15g},'
             for m in range(mpol + 1)]
    if case == 'lopsided':
        text += [f'  rbs(0,{m}) = {rbs[m]:.15g}, zbc(0,{m}) = {zbc[m]:.15g},'
                 for m in range(mpol + 1)]
    text += profiles
    # The angle of the lopsided edge turns too fast below the edge with the harmonic lambda
    text += ["  radial_elements = 32, lambda_form = 'spline'," if case == 'lopsided'
             else '  radial_elements = 16,',
             f"  map_mpol = {mpol + 4}, map_ntor = 0, raxis_cc = 1.0,",
             f"  max_iterations = 400, wout_file = '{name}.nc'", '/']
    with open(name + '.nml', 'w') as f:
        f.write('\n'.join(text) + '\n')
    build = os.environ.get('MILCA_BUILD', 'build')
    subprocess.run([f'{build}/nested_equilibrium', '--config', name + '.nml'], check=True)


def solovev(q0, name):
    # psi_N = r^2, R^2 = 1 + 2 a r cos t, Z = a e r sin t/R, F = 1 T m
    a, e = SOLOVEV['a'], SOLOVEV['e']
    psi = e*a*a/(2*q0)
    p0 = 2*psi**2*(e*e + 1)/(a*e)**2/MU0
    q = np.vectorize(lambda x: q0*np.mean((1 + 2*a*np.sqrt(x)*np.cos(TURN))**-1.5))
    node, weight = np.polynomial.legendre.leggauss(40)
    x = (1 - np.cos(np.pi*np.arange(41)/40))/2
    flux = np.array([np.pi*psi*v*np.sum(weight*q(v*(node + 1)/2)) for v in x])
    fit = np.polynomial.polynomial.polyfit
    iota, pressure = fit(flux/flux[-1], 1/q(x), 7), fit(flux/flux[-1], p0*(1 - x), 7)
    solve('solovev', name, flux[-1],
          [f'  iota({k}) = {iota[k]:.15g}, pressure({k}) = {pressure[k]:.15g},'
           for k in range(8)], 12)


def tokamak(p0, name, case='tokamak'):
    a, e = TOKAMAK['a'], TOKAMAK['e']
    solve(case, name, np.pi*a*a*e,
          [f'  iota(0) = 0.8, prescribe_current = .true., iota_nodes = 12,',
           f'  current(1:2) = {2*CURRENT:.15g}, {-CURRENT:.15g},',
           f'  pressure(0:2) = {p0:.15g}, {-2*p0:.15g}, {p0:.15g},'], 10)
    fluxgrid(name)


def lopsided(p0, name):
    tokamak(p0, name, 'lopsided')


def fluxgrid(name, nr=320, nt=128):
    """DCON's fluxgrid file on surfaces uniform in sqrt(s), where R and Z are smooth."""
    import netCDF4
    from scipy.interpolate import CubicSpline
    data = netCDF4.Dataset(name + '.nc')
    get = lambda key: np.array(data[key][:], float)
    xm, rmnc, zmns, bvco = get('xm'), get('rmnc'), get('zmns'), get('bvco')
    rmns, zmnc = (get(k) if k in data.variables else 0*rmnc for k in ('rmns', 'zmnc'))
    s = np.linspace(0, 1, rmnc.shape[0])
    rho, x = np.sqrt(s), np.arange(1, nr + 1)/nr
    half = s[1:] - s[1]/2
    f = abs(CubicSpline(half, bvco[1:])(x**2))
    iota = abs(CubicSpline(s, get('iotaf'))(x**2))
    pressure = MU0*CubicSpline(s, get('presf'))(x**2)
    t = 2*np.pi*np.arange(nt + 1)/nt
    cos, sin = np.cos(np.outer(xm, t)), np.sin(np.outer(xm, t))

    def radial(c, order):
        return np.array([CubicSpline(np.r_[-rho[:0:-1], rho],
                                     np.r_[(-1)**int(m)*c[:0:-1, k], c[:, k]])(x, order)
                         for k, m in enumerate(xm)]).T

    def field(c, s, order):
        return radial(c, order) @ cos + radial(s, order) @ sin
    r, z = field(rmnc, rmns, 0), field(zmnc, zmns, 0)
    rt, zt = field(xm*rmns, -xm*rmnc, 0), field(xm*zmns, -xm*zmnc, 0)
    jac = abs(r*(field(rmnc, rmns, 1)*zt - rt*field(zmnc, zmns, 1)))
    btheta = (iota*2*x*abs(get('phi')[-1])/(2*np.pi))[:, None]/jac
    row = lambda v: ' '.join(f'{u:.15e}' for u in v)
    with open(name + '.fg', 'w') as out:
        print(nr - 1, nt, 0, sep='\n', file=out)
        print(row([f[0], pressure[0], 1/iota[0]]), file=out)
        print(row([np.sum(rmnc[0, xm == 0]), np.sum(zmnc[0, xm == 0]), 1]), file=out)
        for k in range(nr):
            print(row([f[k], pressure[k], 1/iota[k]]), file=out)
            for j in range(nt + 1):
                print(row([r[k, j], z[k, j], btheta[k, j]*rt[k, j], btheta[k, j]*zt[k, j],
                           f[k]/r[k, j]]), file=out)


def wall(case, distance, name):
    r, z, rt, zt = edge(case)
    step = distance*(r.max() - r.min())/2/np.hypot(rt, zt)
    rbc, rbs, zbc, zbs = harmonics(r + step*zt, z - step*rt, 29)
    np.savetxt(name, np.c_[np.arange(30), np.zeros(30), rbc, zbs, rbs, zbc],
               '%d %d' + 4*' %.12g')


if __name__ == '__main__':
    if len(sys.argv) == 5 and sys.argv[1] == 'wall':
        wall(sys.argv[2], float(sys.argv[3]), sys.argv[4])
    elif len(sys.argv) == 4 and sys.argv[1] in ('solovev', 'tokamak', 'lopsided'):
        globals()[sys.argv[1]](float(sys.argv[2]), sys.argv[3])
    else:
        sys.exit(__doc__)
