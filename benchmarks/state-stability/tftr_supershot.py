"""TFTR supershot 66887 and its D-T projection: stored energy, beta, current and ideal stability of the
equilibrium with the published profiles, against TRANSP, STBAL and PEST in R. V. Budny, Nucl. Fusion 34,
1247 (1994) (docs/stability-benchmarks.md, "TFTR supershot with beam ions").

usage: tftr_supershot.py NESTED_EQUILIBRIUM WORK [THREADS [ELEMENTS CELLS]]

Read from the figures of the paper: gradient of the total pressure (9c), poloidal flux over x, the root of the
toroidal flux (6b), minor radius over x (6b), density and mean energy of the beam ions (3c, 11a, 8). The pressure is 2/3 of the
energy density. q = 0.9 on the axis, at the edge that of 1.65 MA. Circle R_0 = 2.45 m, a = 0.8 m, 4.76 T.
Needs netCDF4 and scipy."""
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import PchipInterpolator

program, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
threads = sys.argv[3] if len(sys.argv) > 3 else '8'
elements, cells = (int(x) for x in sys.argv[4:6]) if len(sys.argv) > 5 else (16, 96)
major, minor, field, plasma_current = 2.45, 0.8, 4.76, 1.65e6
MU0, CHARGE = 4e-7*np.pi, 1.602177e-19

grid = np.arange(21)/20
slope = {  # -dp/dr [MJ/m^4] at x = 0, 0.05, ..., 1
    'DD': (0, .234, .382, .600, .733, .801, .795, .770, .715, .602, .481, .400, .359, .306, .247, .211, .187, .150, .122, .101, .096),
    'DT': (0, .538, .658, .824, .863, .854, .881, .881, .786, .626, .499, .438, .382, .322, .273, .230, .187, .154, .122, .110, .103)}
edge_pressure = {'DD': 1.7e3, 'DT': 2.0e3}  # density times temperatures at x = 1, figures 3 and 8 [Pa]
reading = 0.016  # error of a value of 9c [MJ/m^4], 2 % of its largest
critical = 3.5  # T, below the field of the plasma, so T_perp = T_par is isotropic
tenths = np.arange(11)/10
beam_density = {'DD': (1.40, 1.58, 1.66, 1.46, 1.25, .91, .60, .37, .20, .06, .02),
                'DT': (1.79, 1.76, 1.61, 1.52, 1.26, .94, .65, .39, .20, .07, .02)}  # 1e19/m^3
beam_energy = (77.5, 74, 69.5, 61, 57, 52, 49, 45.5, 43, 41, 54)  # keV, D ions of the D-T case, T ions within 3 keV
split = {'DD': (0.70, 0.91), 'DT': (0.80, 1.08)}  # energy of the beam ions along and across the field [MJ]
published = {'DD': (3.42, 0.783, 1.85), 'DT': (3.69, 0.842, 1.99)}  # energy [MJ], beta [%], beta_N
radius = (0, .0545, .1089, .1612, .2153, .2667, .3151, .3664, .4177, .4719, .5217, .5706, .6219, .6722, .723, .7735, .824, .872, .9164, .96, 1)  # r/a
flux_x = np.array([.10, .15, .20, .25, .30, .35, .40, .50, .55, .60, .65, .70, .80, .85, .95])
flux_p = np.array([.0234, .0537, .0941, .1401, .1977, .2604, .3217, .4630, .5262, .5914, .6546, .7197, .8222, .8725, .9597])

knots = np.linspace(0, 1, 201)**2


def transform(edge):
    """iota as polynomial in s with q on the axis and at the edge, the rest from the poloidal flux, and the error of this"""
    line = np.polynomial.Polynomial([1/0.9, 1/edge - 1/0.9])
    free = [np.polynomial.Polynomial([0, -1] + [0]*(k - 2) + [1]) for k in (2, 3, 4)]
    part = lambda f: f.integ()(flux_x**2) - flux_p*f.integ()(1)
    weights = np.linalg.lstsq(np.array([part(f) for f in free]).T, -part(line), rcond=None)[0]
    iota = line + sum(w*f for w, f in zip(weights, free))
    return iota, max(abs(iota.integ()(flux_x**2)/iota.integ()(1) - flux_p))


def profiles(case, shift=0):
    """Total pressure, its beam part as isotropic pressure, both at the knots [Pa]. The gradient is shifted by shift readings"""
    gradient = PchipInterpolator(grid, (np.array(slope[case]) + shift*reading*np.sign(grid))*1e6*minor*PchipInterpolator(grid, radius)(grid, 1))
    inner = gradient.antiderivative()
    total = edge_pressure[case] + inner(1) - inner(np.sqrt(knots))
    beam = PchipInterpolator(tenths, np.array(beam_density[case])*np.array(beam_energy))(np.sqrt(knots))*1e22*CHARGE*2/3
    # the anisotropic species takes a polynomial, which is the beam of all cases, the thermal plasma is the rest
    smooth = np.polynomial.Polynomial.fit(knots, beam, 12, domain=[0, 1], window=[0, 1])
    print(f'{case}: polynomial of the beam pressure within {max(abs(smooth(knots) - beam))/max(beam):.1e}')
    return total, smooth(knots), smooth.coef


def solve(label, pressure, flux, iota, hot=None, t=1.0, files=()):
    path = work/label
    path.mkdir(parents=True, exist_ok=True)
    numbers = lambda name, v: f' {name} = ' + ', '.join(f'{x:.12g}' for x in v)
    derivative = np.gradient(pressure, knots, edge_order=2)
    lines = ['&nested_input', f' mpol = 1, ntor = 0, phiedge = {flux:.12g}',
             f' rbc(0,0) = {major}, rbc(0,1) = {minor}, zbs(0,1) = {minor}',
             numbers('iota', iota.coef), " pressure_type = 'hermite', n_knots = 201",
             numbers('profile_knots', knots), numbers('pressure_values', pressure), numbers('pressure_slopes', derivative),
             f" radial_elements = {elements}, map_mpol = 12, error_band = F, wout_file = 'wout.nc'"]
    if hot is not None:
        lines += [numbers('hot_pressure', hot), f' hot_anisotropy = {t}, hot_critical_field = {critical}']
    if files:
        lines += [' stability_files = ' + ', '.join(f"'{f}.nml'" for f in files),
                  ' stability_margin = ' + ', '.join("'pressure'" for _ in files)]
    (path/'case.nml').write_text('\n'.join(lines) + '\n/\n')
    for name, gam in (('kink', 5/3), ('rigid', 0)):
        (path/f'{name}.nml').write_text(
            f"&stability\n mass_density = 1.9e-7, chart = 'vmec', conjugates = F, rows = -1,0,10, gam = {gam}\n"
            f' delta = 1e-6, cells = {cells}, core = 0, pack = 100, pack_w = 0.02, pack_iota = 1\n ntheta = 96, nzeta = 1\n/\n')
    for name, first in (('ballooning', 2), ('outside', 5)):  # all surfaces, those outside of q = 1
        (path/f'{name}.nml').write_text(
            "&stability\n mass_density = 1.9e-7, problem = 'ballooning', chart = 'vmec'\n"
            f" surfaces = {', '.join(f'{x*x:.6g}' for x in np.arange(first, 20)/20)}\n"
            f" nalpha = 1, nzeta0 = 1, turns = 20, points = 2000\n/\n")
    with open(path/'log', 'w') as log:
        subprocess.run([program, '--config', 'case.nml'], cwd=path, stdout=log, stderr=log, check=True,
                       env=os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive'})
    return path


def volume_mean(path, p):
    """Mean of p(s) over the volume, the volume, and R B of the vacuum"""
    theta = 2*np.pi*np.arange(64)/64
    with Dataset(path/'wout.nc') as f:
        m, r, z, covariant = (np.asarray(f[k][:]) for k in ('xm', 'rmnc', 'zmns', 'bvco'))
    inside = abs(np.mean((r @ np.cos(np.outer(m, theta)))**2*((m*z) @ np.cos(np.outer(m, theta))), axis=1))*2*np.pi**2
    half = (np.arange(len(r) - 1) + 0.5)/(len(r) - 1)
    return np.sum(np.diff(inside)*np.interp(half, knots, p))/inside[-1], inside[-1], abs(1.5*covariant[-1] - 0.5*covariant[-2])


for case in ('DD', 'DT'):
    total, beam, shape = profiles(case)
    flux, edge = np.pi*minor**2*field, 5.0
    for _ in range(4):
        iota, error = transform(edge)
        path = solve(f'{case}-flux', total, flux, iota)
        flux *= field*major/volume_mean(path, total)[2]
        with Dataset(path/'output/nested_equilibrium.nc') as f:
            edge *= abs(float(f['ctor'][0]))/plasma_current
    along, across = (x/sum(split[case]) for x in split[case])  # p_par = 2 u_par, p_perp = u_perp, u = 3/2 p
    parallel, perpendicular = 3*along*beam, 1.5*across*beam
    ratio = perpendicular[0]/parallel[0]
    b = field*major/2.6/critical  # at the middle of the surfaces with the beams
    t = ratio/(ratio + (1 - ratio)*b)
    along, across, lower = 3*along, 1.5*across, b/(1 - t + t*b)  # p_par(B) over that at the critical field
    print(f'\n{case}: q at the edge {edge:.3f}, poloidal flux against figure 6b within {error:.4f},'
          f' beam p_perp/p_par {ratio:.3f}, T_perp/T_par {t:.3f}')
    modes, balloons = ('kink', 'rigid'), ('ballooning', 'outside')
    for name, pressure, hot, share, files in (  # isotropic: mean and half of the two pressures, this as hot species; anisotropic
            ('mean', total, None, 1, modes + balloons), ('half', total - beam + (parallel + perpendicular)/2, None, 1, modes + balloons),
            ('one', total - beam, (along + across)/2*shape, 1, modes), ('two', total - beam, along/lower*shape, t, modes)):
        path = solve(f'{case}-{name}', pressure, flux, iota, hot, share, files)
        mean, volume, outside = volume_mean(path, total)
        with Dataset(path/'output/nested_equilibrium.nc') as f:
            current, axis = abs(float(f['ctor'][0])), float(f['raxis_cc'][0])
            results = [np.atleast_1d(f[k][:]) for k in ('stability_rate', 'stability_margin_factor', 'stability_surface')]
        if name == 'mean':
            beta = 2*MU0*mean/field**2
            print(f'          energy [MJ]  beta [%]  beta_N  current [MA]\n published {published[case][0]:8.3f} {published[case][1]:9.3f}'
                  f' {published[case][2]:8.3f}     1.650\n here      {1.5e-6*mean*volume:8.3f} {100*beta:9.3f}'
                  f' {100*beta*minor*field/(current/1e6):8.3f} {current/1e6:9.3f}   R_0 B {outside:.4f} T m, axis {axis:.4f} m')
        for file, rate, factor, surface in zip(files, *results):
            print(f' {name:5s} {file:10s} growth rate {rate:10.4g} 1/s at s = {surface:.3f}, marginal at {factor:.4f} times the pressure', flush=True)
    for shift in (-1, 1):
        pressure = profiles(case, shift)[0]
        path = solve(f'{case}-shift{shift:+d}', pressure, flux, iota, files=('outside',))
        mean, volume, _ = volume_mean(path, pressure)
        with Dataset(path/'output/nested_equilibrium.nc') as f:
            factor, surface = (np.atleast_1d(f[k][:])[0] for k in ('stability_margin_factor', 'stability_surface'))
        print(f' gradient {shift*reading:+.3f} MJ/m^4: energy {1.5e-6*mean*volume:.3f} MJ, outside marginal at {factor:.4f}'
              f' times the pressure, s = {surface:.3f}', flush=True)
