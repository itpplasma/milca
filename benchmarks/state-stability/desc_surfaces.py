"""Rational surfaces of the states of rational_surfaces.py with DESC (docs/steady-plasma.md, "Rational surfaces
and islands"). DESC minimises the force error J x B - grad p on Zernike polynomials, VMEC++ and nested_equilibrium
the energy. Printed are s of each surface and the volume mean of the force error over that of grad(B^2/2 mu0).

usage: desc_surfaces.py CASE RESOLUTION [NOPRESSURE]"""
import re
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import desc.io
from desc.equilibrium import Equilibrium
from desc.grid import LinearGrid
from desc.geometry import FourierRZToroidalSurface
from desc.profiles import PowerSeriesProfile

source = (Path(__file__).resolve().parent/'rational_surfaces.py').read_text()
head = source[:source.index('import vmecpp')] + source[source.index('from netCDF4'):source.index('def nested(')]
case, resolution = sys.argv[1], int(sys.argv[2])
sys.argv = ['x', 'x', '.']
exec(compile(head.replace('from netCDF4 import Dataset', ''), 'cases', 'exec'), dict(globals(), __file__=__file__), found := {})
c = found['cases'][case]
# R = sum rbc cos(m t - n N phi), Z = sum zbs sin(m t - n N phi) in products of cos and sin for DESC
rm, rl, zm, zl = [], [], [], []
add = {}
for (f, n, m), x in c['edge'].items():
    k = abs(n)
    sign = np.sign(n) if n else 0
    if f == 'rbc':
        add['r', m, k] = add.get(('r', m, k), 0) + x              # cos cos
        if m and n:
            add['r', -m, -k] = add.get(('r', -m, -k), 0) + sign*x  # sin sin
    else:
        if m:
            add['z', -m, k] = add.get(('z', -m, k), 0) + x         # sin cos
        if n:
            add['z', m, -k] = add.get(('z', m, -k), 0) - sign*x    # cos sin
pick = lambda f: [(x, (m, n)) for (g, m, n), x in add.items() if g == f]
r, z = pick('r'), pick('z')
surface = FourierRZToroidalSurface([x for x, _ in r], [x for x, _ in z], [k for _, k in r], [k for _, k in z],
                                   NFP=c['nfp'], sym=True, check_orientation=True)
p, current = c['pressure'], c['current']
# As in VMEC++ a negative current along phi turns the field of these edges further, and iota < 0 with the angle of DESC
eq = Equilibrium(Psi=c['flux'], NFP=c['nfp'], L=resolution, M=resolution, N=min(resolution, 12) if c['ntor'] else 0, surface=surface,
                 pressure=PowerSeriesProfile([p, -2*p, p], [0, 2, 4]), current=PowerSeriesProfile([-2*current, current], [2, 4]), sym=True)
from desc.continuation import solve_continuation_automatic  # noqa: E402
family = solve_continuation_automatic(eq, verbose=1, ftol=1e-4, jac_chunk_size=500)
eq = family[-1]
eq, _ = eq.solve(ftol=1e-8, xtol=1e-10, gtol=1e-10, maxiter=100, verbose=1, copy=True)
eq.save(f'desc-{case}-{resolution}.h5')
s = np.linspace(0.0025, 1, 400)
grid = LinearGrid(rho=np.sqrt(s), M=2*resolution, N=2*resolution if c['ntor'] else 0, NFP=c['nfp'])
iota = np.asarray(grid.compress(eq.compute('iota', grid=grid)['iota']))
np.save(f'desc-{case}-{resolution}.npy', np.c_[s, iota])
error = eq.compute('<|F|>_vol')['<|F|>_vol']/eq.compute('<|grad(|B|^2)|/2mu0>_vol')['<|grad(|B|^2)|/2mu0>_vol']
print(f'{case} {resolution} force error {float(error):.2e}, iota on axis and edge {iota[0]:.6f} {iota[-1]:.6f}')
value = lambda x: np.interp(x, s, abs(iota))
for m, n in {'w7x': ((5, 5),), 'qa': ((5, 3), (2, 1), (7, 3)), 'tokamak': ((1, 1), (3, 2))}[case]:
    f = abs(iota) - n/m
    for k in np.flatnonzero(f[1:]*f[:-1] < 0):
        print(f'{case} {resolution} {m}/{n} s = {s[k] - f[k]*(s[k + 1] - s[k])/(f[k + 1] - f[k]):.6f}')
