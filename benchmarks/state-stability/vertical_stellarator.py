"""Vertical mode of an elongated plasma with external rotational transform against the energy of G. Y. Fu,
Phys. Plasmas 7, 1079 (2000), PPPL-3368, eq. (15) (docs/stability-benchmarks.md, "Vertical mode of a
stellarator").

usage: vertical_stellarator.py NESTED_EQUILIBRIUM WORK [THREADS [NVZ CASE]]

Ellipse with half axes 1 and 1.6 m, R_0 = 40 to 160 m, 1 T, uniform current, and a deformation of the
edge by 0.1, 0.07 or 0.05 m that turns once in 8 pi or 16 pi m, whose transform adds to that of the current or
subtracts from it. For a rigid shift of a straight plasma without a wall, (15) is, divided by its
kinetic energy,
    gamma^2 = (iota/k^2) ((k^2 + 1) iota_c - (k + 1) iota) (v_A/R_0)^2,
k the elongation, iota_c the part of the current, and for a horizontal shift the same with 1/k for k. The
larger one is compared. iota_ext is that of the state without current. The limit is the zero of gamma^2 on
the line through the last two unstable states.
NVZ CASE: only this case, for instance limit-0.07-80-10, with NVZ axial points of the vacuum per period.
Equilibria already in WORK are used again. Needs netCDF4."""
import os
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

program, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
threads = sys.argv[3] if len(sys.argv) > 3 else '8'
only = sys.argv[5] if len(sys.argv) > 5 else None
k, density = 1.6, 1e-7
far = (1, 1.5, 2, 1.5, 1.2, 1, 0.9, 0.8, 0.7, 0.65, 0.6, 0.55, 0.5, 0.4, 0.3, 0.2, 0.1, 0)
print('limit of Fu: iota_ext/iota =', round((k**2 - k)/(k**2 + 1), 4))
limits = []
for name, shift, sign, major, nfp, factors in (
        ('a', 0.1, 1, 40.0, 10, far), ('b', 0.1, -1, 40.0, 10, far), ('c', 0.07, 1, 40.0, 10, far), ('d', 0.07, -1, 40.0, 10, far),
        *((f'limit-{shift}-{major:.0f}-{nfp}', shift, 1, major, nfp, None) for shift, major, nfp in (
            (0.1, 40.0, 10), (0.07, 40.0, 10), (0.05, 40.0, 10), (0.1, 80.0, 10), (0.07, 80.0, 10), (0.05, 80.0, 10),
            (0.1, 80.0, 20), (0.07, 80.0, 20), (0.1, 160.0, 20), (0.1, 80.0, 5), (0.1, 160.0, 10)))):
    if only not in (None, name):
        continue
    unit = 1/np.sqrt(4e-7*np.pi*density)/major
    if factors is None:  # around the limit of Fu, with the transform of a = 0.1 m scaled
        limit = 63.2*shift**2*nfp/10
        factors = (limit,) + tuple(round(limit*x, 5) for x in (1.4, 1.2, 1.1, 1.06, 1.03, 0.97, 0.8, 0.6, 0.4, 0.2)) + (0,)
    # twice the points where a period is 100 m long instead of 25 or 50 m
    nvz = int(sys.argv[4]) if only else 128 if major/nfp > 10 else 64
    path = work/name
    path.mkdir(parents=True, exist_ok=True)
    (path/'scan.nml').write_text(
        f"&nested_input\n nfp = {nfp}, mpol = 1, ntor = 1, phiedge = {np.pi*(k - shift**2)!r}\n"
        f" rbc(0,0) = {major}, rbc(0,1) = 1, zbs(0,1) = {k}, rbc({sign},1) = {shift}, zbs({sign},1) = {-shift}\n"
        f" iota = 0.2, prescribe_current = T, current(1) = {2e6/major}\n radial_elements = 8, map_mpol = 6, map_ntor = 3\n"
        f" stability_files = 'vertical.nml'\n sequence_current = {', '.join(map(str, factors))}\n/\n")
    table = (f'0,-6,6, {-nfp},-5,9, {nfp},-9,5', 48, 32, 12) if name in 'abcd' else \
        (f'0,-9,9, {-nfp},-8,12, {nfp},-12,8, {-2*nfp},-5,9, {2*nfp},-9,5', 64, 48, 20)
    (path/'vertical.nml').write_text(
        f"&stability\n mass_density = {density}, chart = 'vmec', conjugates = F, rows = {table[0]}\n"
        " free = T, gam = 0, delta = 1e-7, cells = 12, core = 0\n"
        f" nvt = {table[1]}, nvz = {nvz}, ntheta = {table[2]}, nzeta = {table[3]}\n/\n")
    if not (path/'output/nested_equilibrium.nc').exists():
        subprocess.run([program, '--config', 'scan.nml'], cwd=path, stdout=open(path/'log', 'w'), check=True,
                       env=os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive'})
    with Dataset(path/'output/nested_equilibrium.nc') as f:
        rate = np.asarray(f['sequence_rate'][:]).ravel()/unit
        iota = np.asarray(f['sequence_iota'][:]).mean(axis=1)
    external = iota[-1]
    asymmetry = re.search(r'asymmetry of the vacuum matrix *(\S+)', (path/'log').read_text())[1]
    print(f'\n{name}: nvz {nvz}, asymmetry of the vacuum matrix {asymmetry}, shift {shift}, R_0 {major:.0f}, {nfp} periods, iota_ext {external:.4f}\n iota_ext/iota  gamma R_0/v_A      (15)  ratio')
    for total, found in list(zip(iota, rate))[1:]:
        square, axis = max((total/x**2*((x**2 + 1)*(total - external) - (x + 1)*total), axis)
                           for x, axis in ((k, 'vertical'), (1/k, 'horizontal')))
        want = np.sqrt(max(square, 0))
        print(f'{external/total:14.4f} {found:14.5f} {want:9.5f}',
              f' {found/want:6.4f} {axis}' if want > 0 else '')
    if external > 0:
        ratio, square = zip(*sorted((external/x, y**2) for x, y in set(zip(iota, rate)) if y > 0)[-2:])
        zero = ratio[1] + square[1]*(ratio[1] - ratio[0])/(square[0] - square[1])
        print('limit', round(zero, 4))
        if name.startswith('limit'):
            limits.append((shift, major, nfp/major, zero))
if only:
    sys.exit()
# (15) leaves out the next orders in the deformation, the wave number nfp/R_0 [1/m] and 1/R_0. All
# three are even by symmetry
shift, major, wave, zero = np.array(limits).T
orders = np.stack([np.ones(len(zero)), shift**2, wave**2, 1/major**2], axis=1)
fit = np.linalg.lstsq(orders, zero, rcond=None)[0]
print(f'\nlimit = {fit[0]:.4f} {fit[1]:+.3f} shift^2 {fit[2]:+.3f} (nfp/R_0)^2 {fit[3]:+.2f}/R_0^2,'
      f' largest deviation {max(abs(zero - orders @ fit)):.1e}')
