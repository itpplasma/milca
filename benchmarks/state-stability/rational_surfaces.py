"""Rational surfaces of two states with prescribed current: rational_s of nested_equilibrium against VMEC++,
and its derivatives against VMEC++ states with changed current and pressure
(docs/steady-plasma.md, "Rational surfaces and islands"). Equilibria already in WORK are used again.

usage: rational_surfaces.py NESTED_EQUILIBRIUM WORK [THREADS [CASE [ELEMENTS MODES]]]

tokamak: circle R_0 = 3 m, a = 1 m, 1 T, I = 1 MA (2s - s^2), p = 8 kPa (1 - s)^2.
qa: edge of precise-qa-bootstrap.nml, Landreman, Buller and Drevlak 2022, CC BY 4.0, 52 T m^2, with
I = 2.7 MA (2s - s^2), p = 200 kPa (1 - s)^2.
w7x: edge of w7x-current.nml, I = 50 kA (2s - s^2), no pressure. Needs vmecpp (MIT) and netCDF4."""
import os
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
import vmecpp
from netCDF4 import Dataset

program, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
threads = sys.argv[3] if len(sys.argv) > 3 else '8'
decks = Path(__file__).resolve().parents[2]/'examples/nested-equilibrium'


def harmonics(text):
    return {(f, int(n), int(m)): float(x) for f, n, m, x in
            re.findall(r'(rbc|zbs)\((-?\d+),(\d+)\)\s*=\s*([-+0-9.eEdD]+)', text)}


cases = {
    'tokamak': dict(nfp=1, mpol=1, ntor=0, flux=np.pi, current=1e6, pressure=8e3, n=(1, 2), modes=(12, 0),
                    elements=16, edge={('rbc', 0, 0): 3.0, ('rbc', 0, 1): 1.0, ('zbs', 0, 1): 1.0}),
    'qa': dict(nfp=2, mpol=6, ntor=6, flux=51.868265912734969, current=2.7e6, pressure=2e5, n=(1, 2, 3), modes=(8, 8),
               elements=10, edge=harmonics((decks/'precise-qa-bootstrap.nml').read_text())),
    'w7x': dict(nfp=5, mpol=6, ntor=6, flux=2.1907427, current=5e4, pressure=0.0, n=(5,), modes=(8, 8),
                elements=12, edge=harmonics((decks/'w7x-current.nml').read_text()),
                axis=re.search(r'deck_raxis_cc.*?(?=\n *max_iterations)', (decks/'w7x-current.nml').read_text(), re.S)[0])}
if len(sys.argv) > 4:
    cases = {sys.argv[4]: cases[sys.argv[4]]}
if len(sys.argv) > 6:  # radial elements of the map and harmonics of both codes
    for c in cases.values():
        c['elements'], c['modes'] = int(sys.argv[5]), (int(sys.argv[6]), min(int(sys.argv[6]), 99*c['ntor']))


def nested(name, c):
    path = work/name
    path.mkdir(parents=True, exist_ok=True)
    lines = ['&nested_input', f" nfp = {c['nfp']}, mpol = {c['mpol']}, ntor = {c['ntor']}, phiedge = {c['flux']!r}"]
    lines += [f' {f}({n},{m}) = {x!r}' for (f, n, m), x in c['edge'].items()]
    lines += [f" iota = 0.4, prescribe_current = T, current(1:2) = {2*c['current']}, {-c['current']}",
              f" pressure = {c['pressure']}, {-2*c['pressure']}, {c['pressure']}",
              f" radial_elements = {c['elements']}, map_mpol = {c['modes'][0]}, map_ntor = {c['modes'][1]}",
              f" rational_n = {', '.join(map(str, c['n']))}, rational_m = 8, error_band = T, max_iterations = 400", c.get('axis', '')]
    (path/'case.nml').write_text('\n'.join(lines) + '\n/\n')
    if not (path/'output/nested_equilibrium.nc').exists():
        log = open(path/'log', 'w')
        subprocess.run([program, '--config', 'case.nml'], cwd=path, stdout=log, stderr=log, check=True,
                       env=os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive'})
    with Dataset(path/'output/nested_equilibrium.nc') as f:
        get = lambda key: np.atleast_1d(np.asarray(f[key][:]))
        s = get('rational_s')  # no band where the coarser equilibria do not approach the finest
        band = get('rational_s_band') if 'rational_s_band' in f.variables else np.full(len(s), np.nan)
        return get('rational_mode').reshape(-1, 2), s, band, \
            get('rational_ln_current'), get('rational_ln_pressure')


def vmec(c, current=1.0, pressure=1.0, surfaces=(51, 101, 201)):
    """iota on the half mesh of each resolution"""
    mpol, ntor = c['modes'][0] + 1, c['modes'][1]
    rbc, zbs = np.zeros((mpol, 2*ntor + 1)), np.zeros((mpol, 2*ntor + 1))
    for (f, n, m), x in c['edge'].items():
        (rbc if f == 'rbc' else zbs)[m, ntor + n] = x
    found = []
    for ns in surfaces:
        steps = [n for n in (13, 25, 51, 101, 201, 401) if n <= ns]
        one = vmecpp.VmecInput(
            nfp=c['nfp'], mpol=mpol, ntor=ntor, phiedge=c['flux'], lasym=False, lfreeb=False, ncurr=1,
            curtor=-current*c['current'],  # its poloidal angle runs the other way, a negative current gives iota > 0 here
            pcurr_type='power_series', ac=np.array([2.0, -2.0]), pmass_type='power_series', gamma=0.0,
            am=pressure*c['pressure']*np.array([1.0, -2.0, 1.0]), pres_scale=1.0, rbc=rbc, zbs=zbs,
            raxis_c=rbc[0, ntor:].copy(), zaxis_s=-zbs[0, ntor:], ns_array=np.array(steps),
            ftol_array=np.full(len(steps), 1e-12), niter_array=np.full(len(steps), 20000), delt=0.7)
        wout = vmecpp.run(one, max_threads=int(threads), verbose=False).wout
        found.append(((np.arange(ns - 1) + 0.5)/(ns - 1), np.asarray(wout.iotas)[1:]))
    return found


def position(profile, m, n, near):
    """s where |iota| = |n/m| next to near, from the cubic through the four surfaces around it"""
    s, iota = profile
    k = int(np.clip(np.searchsorted(s, near) - 2, 0, len(s) - 4))
    cubic = np.polynomial.polynomial.polyfit(s[k:k + 4] - near, abs(iota[k:k + 4]) - abs(n/m), 3)
    roots = np.polynomial.polynomial.polyroots(cubic)
    roots = roots[abs(roots.imag) < 1e-9].real
    return near + roots[np.argmin(abs(roots))]


print('   m   n        s      band   VMEC++     error  difference  d s/d ln I   VMEC++  d s/d ln p   VMEC++')
for name, c in cases.items():
    modes, s, band, by_current, by_pressure = nested(name, c)
    print(name)
    step = 0.02
    base = vmec(c)
    moved = [vmec(c, *x, surfaces=(101,))[0] for x in ((1 + step, 1), (1 - step, 1), (1, 1 + step), (1, 1 - step))]
    for k, (m, n) in enumerate(modes):
        at = [position(p, m, n, s[k]) for p in base]
        limit, error = at[2] + (at[2] - at[1])/3, abs(at[2] - at[1])/3
        q = [position(p, m, n, s[k]) for p in moved]
        print(f'{m:4.0f}{n:4.0f} {s[k]:9.5f} {band[k]:8.1e} {limit:9.5f} {error:8.1e} {s[k] - limit:10.1e}'
              f' {by_current[k]:10.4f} {(q[0] - q[1])/(2*step):9.4f} {by_pressure[k]:10.5f} {(q[2] - q[3])/(2*step):9.5f}', flush=True)
