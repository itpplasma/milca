"""Pressure limit of the external kink n = 1 from stability_margin of nested_equilibrium, against DCON and
with anisotropic fast ions (docs/steady-plasma.md, "Stability of the state").

usage: pressure_limit.py NESTED_EQUILIBRIUM WORK [THREADS]

The tokamak is that of dcon_compare.py: R_0 = 1 m, a = 0.33 m, elongation 1.6, triangularity 0.2, B_0 = 1 T,
I = 360 kA (1 - (1 - s)^2), p = p_0 (1 - s)^2, no wall. Fast ions with T_perp/T_par = t, proportional to
(1 - s)^2 at B_c = 1 T, replace a share of p. Each case with them is repeated with the isotropic pressure
(p_par + p_perp)/2 or (p_par + 2 p_perp)/3, averages over the surfaces of its equilibrium. Compared are the
volume averages of (p_par + p_perp)/2 at the limit. Needs netCDF4."""
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'stellarator-stability'))
import dcon_compare  # noqa: E402

program, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
threads = sys.argv[3] if len(sys.argv) > 3 else '8'
MU0, DCON = 4e-7*np.pi, 3.002e4  # p_0 [Pa] of DCON, docs/stability-benchmarks.md
start, share = 2.5e4, 0.4
parabola = np.array([1.0, -2.0, 1.0])


def run(label, pressure, hot=0.0, t=1.0, delta=1e-5, cells=96):
    """Factor of the pressure at the limit, its change in the last step, and the wout file"""
    path = work/label
    path.mkdir(parents=True, exist_ok=True)
    rbc, _, _, zbs = dcon_compare.harmonics(*dcon_compare.edge('tokamak')[:2], 10)
    lines = ['&nested_input', f' mpol = 10, ntor = 0, phiedge = {np.pi*0.33**2*1.6:.15g}']
    lines += [f' rbc(0,{m}) = {rbc[m]:.15g}, zbs(0,{m}) = {zbs[m]:.15g}' for m in range(11)]
    lines += [' iota = 0.8, prescribe_current = T', f' current(1:2) = {2*dcon_compare.CURRENT}, {-dcon_compare.CURRENT}',
              ' pressure = ' + ', '.join(f'{x:.12g}' for x in pressure),
              ' radial_elements = 16, map_mpol = 14, error_band = F',
              " wout_file = 'wout.nc', stability_files = 'kink.nml', stability_margin = 'pressure'"]
    if hot > 0:
        lines += [' hot_pressure = ' + ', '.join(f'{x:.12g}' for x in hot*parabola),
                  f' hot_anisotropy = {t}, hot_critical_field = 1']
    (path/'case.nml').write_text('\n'.join(lines) + '\n/\n')
    (path/'kink.nml').write_text(
        "&stability\n mass_density = 3.34e-7, chart = 'vmec', conjugates = F, rows = -1,-6,20, free = T\n"
        f' gam = 0, delta = {delta}, cells = {cells}, pack = 100, pack_w = 0.01, pack_iota = 0.5\n'
        ' nvt = 96, nvz = 16, ntheta = 96, nzeta = 1\n/\n')
    with open(path/'log', 'w') as log:
        subprocess.run([program, '--config', 'case.nml'], cwd=path, stdout=log, stderr=log, check=True,
                       env=os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive'})
    with Dataset(path/'output/nested_equilibrium.nc') as f:
        assert f['stability_margin_open'][0] == 0, label
        return (float(f['stability_margin_factor'][0]), float(f['stability_margin_change'][0]),
                float(f['stability_margin_ln_current'][0]), path/'wout.nc')


def averages(wout, pressure, hot, t):
    """Surface averages of p_par and p_perp on s, (24c) of docs/spline-fourier-map.md, and dV/ds"""
    with Dataset(wout) as f:
        m, r, z, lam = (np.asarray(f[k][:]) for k in ('xm', 'rmnc', 'zmns', 'lmns'))
        iota, flux = np.asarray(f['iotas'][1:]), abs(f['phi'][-1])/(2*np.pi)
    theta = 2*np.pi*np.arange(256)/256
    cos, sin = np.cos(np.outer(m, theta)), np.sin(np.outer(m, theta))
    s = (np.arange(len(r) - 1) + 0.5)/(len(r) - 1)
    half = lambda c: (c[1:] + c[:-1])/2
    across_s = lambda c: (c[1:] - c[:-1])*(len(r) - 1)
    major, rt, zt = half(r) @ cos, half(-m*r) @ sin, half(m*z) @ cos
    g = abs(major*(rt*(across_s(z) @ sin) - (across_s(r) @ cos)*zt))
    b = flux/g*np.sqrt(iota[:, None]**2*(rt**2 + zt**2) + (1 + (m*lam[1:]) @ cos)**2*major**2)

    def h(b):
        u = t*(1 - b)
        v = np.maximum(u, 0)
        return b*np.where(b >= 1, 1/(1 - u), (1 + u - 2*v**2.5)/np.where(abs(u) == 1, 1, 1 - u**2))
    step = 1e-4
    parallel = h(b)
    across = parallel - b*(h(b + step) - h(b - step))/(2*step)
    mean = lambda x: np.sum(x*g, 1)/np.sum(g, 1)
    shape, p = (1 - s)**2, np.polynomial.polynomial.polyval(s, pressure)
    return s, p + hot*shape*mean(parallel), p + hot*shape*mean(across), np.mean(g, 1)


def fitted(s, p):
    """Coefficients of p = (1 - s)^2 times a polynomial. The bend where the field on the
    axis is B_c leaves an error near the axis below 1e-3 of the pressure there"""
    fit = np.polynomial.polynomial.polyfit(s, p/(1 - s)**2, 11)
    assert np.max(abs(np.polynomial.polynomial.polyval(s, fit)*(1 - s)**2 - p)) < 1e-3*p[0]
    return np.polynomial.polynomial.polymul(fit, parabola)


print('p_0 at the limit [Pa]: threshold in gamma R_0/v_A, cells, p_0, p_0/DCON - 1, d ln p_0/d ln I')
limits = []
for delta, cells in ((1e-5, 96), (1e-5, 144), (1e-6, 144)):
    factor, change, slope, wout = run(f'plain-{delta}-{cells}', start*parabola, delta=delta, cells=cells)
    limits.append(factor*start)
    print(f'{np.sqrt(delta):9.2e} {cells:5d} {factor*start:10.1f} +- {change*start:5.1f} {factor*start/DCON - 1:9.4f} {slope:8.3f}', flush=True)
gamma = np.sqrt([1e-5, 1e-6])
zero = (limits[2]*gamma[0] - limits[1]*gamma[1])/(gamma[0] - gamma[1])
print(f'linear in gamma to 0 {zero:10.1f} {zero/DCON - 1:20.4f}')
s, p, _, volume = averages(wout, zero*parabola, 0, 1)
beta = 2*MU0*np.sum(p*volume)/np.sum(volume)
print(f'beta {100*beta:.3f} %, beta_N = {100*beta*0.33*1/0.36:.2f}')
print('fast ions: t, (p_par + p_perp)/2 at the limit [Pa], relative error of that and of the mean as isotropic pressure')
for t in (0.25, 0.5, 2.0, 4.0):
    pressure, hot = (1 - share)*start*parabola, share*start*2/(1 + t)
    factor, change, _, wout = run(f'hot-{t}', pressure, hot, t)
    s, along, across, volume = averages(wout, pressure, hot, t)
    average = lambda x: np.sum(x*volume)/np.sum(volume)
    half, mean = (along + across)/2, (along + 2*across)/3
    limit = factor*average(half)
    found = [run(f'{name}-{t}', fitted(s, x))[0]*average(half) for name, x in (('half', half), ('mean', mean))]
    print(f'{t:5.2f} {limit:10.1f} +- {change*average(half):5.1f} {found[0]/limit - 1:9.4f} {found[1]/limit - 1:9.4f}', flush=True)
