"""Step 4b: stellarator-symmetric Fourier fit of the traced surface.

usage: fourier.py RUNDIR [--keep M N]
R = sum rbc(n,m) cos(m theta - n nfp phi), Z = sum zbs(n,m) sin(m theta - n nfp phi)
(VMEC convention). theta is the geometric angle about the magnetic axis in each
plane (--angle geometric) or the normalised arclength from the point at
geometric angle 0 (--angle arclength); both respect stellarator symmetry.
Fit error = distance of the raw Poincare points from the fitted curves.
The 64 planes per period resolve ntor <= 31.
"""
import argparse
import json
import os
import numpy as np
from surfdist import point_curve_distance, closed_spline

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('--keep', type=int, nargs=2, default=[32, 24])
ap.add_argument('--angle', choices=['geometric', 'arclength'], default='arclength')
a = ap.parse_args()

x = np.loadtxt(os.path.join(a.run, 'surface_s1.00.txt'))
pc = np.load(os.path.join(a.run, 'poincare.npz'))
nfp = int(pc['nfp'])
if a.angle == 'arclength':
    out = []
    for ph in np.unique(x[:, 0]):
        P = x[x[:, 0] == ph][:, 2:4]
        sp, L = closed_spline(P)
        t = L * np.arange(P.shape[0]) / P.shape[0]
        out.append(np.column_stack([np.full(t.size, ph), 2 * np.pi * t / L, sp(t)]))
    x = np.concatenate(out)
x = x[::4]   # 256 angles per plane
phi, th, R, Z = x[:, 0], x[:, 1], x[:, 2], x[:, 3]


def basis(M, N, th, phi):
    modes = [(0, n) for n in range(N + 1)] + [(m, n) for m in range(1, M + 1) for n in range(-N, N + 1)]
    arg = np.array([m * th - n * nfp * phi for m, n in modes]).T
    return modes, np.cos(arg), np.sin(arg)


ladder = []
for M, N in [(5, 4), (8, 8), (12, 12), (16, 16), (24, 24), (32, 24), (40, 24)]:
    modes, C, S = basis(M, N, th, phi)
    rbc = np.linalg.lstsq(C, R, rcond=None)[0]
    zbs = np.linalg.lstsq(S[:, 1:], Z, rcond=None)[0]   # (0,0) sine mode is zero
    zbs = np.r_[0.0, zbs]
    dmax, dsq, n = 0.0, 0.0, 0
    t = 2 * np.pi * np.arange(2048) / 2048
    for j, ph in enumerate(pc['phi']):
        _, Cj, Sj = basis(M, N, t, np.full(t.size, ph))
        curve = np.stack([Cj @ rbc, Sj @ zbs], 1)
        d = point_curve_distance(np.stack([pc['R'][:, j], pc['Z'][:, j]], 1), curve)[0]
        dmax, dsq, n = max(dmax, d.max()), dsq + np.sum(d ** 2), n + d.size
    row = {'mpol': M, 'ntor': N, 'max_m': dmax, 'rms_m': np.sqrt(dsq / n)}
    print('mpol %2d ntor %2d: fit error max %.2e m rms %.2e m' % (M, N, dmax, row['rms_m']), flush=True)
    ladder.append(row)
    if [M, N] == a.keep:
        keep = {'mpol': M, 'ntor': N, 'nfp': nfp, 'max_m': dmax, 'rms_m': row['rms_m'],
                'rbc': [{'n': n, 'm': m, 'value': v} for (m, n), v in zip(modes, rbc)],
                'zbs': [{'n': n, 'm': m, 'value': v} for (m, n), v in zip(modes, zbs) if (m, n) != (0, 0)]}

keep['angle'] = a.angle
json.dump({'ladder': ladder, 'fit': keep}, open(os.path.join(a.run, 'fourier_%s.json' % a.angle), 'w'), indent=1)
with open(os.path.join(a.run, 'boundary_vmec_%s.txt' % a.angle), 'w') as f:
    f.write('! traced vacuum surface, %s angle, mpol %d ntor %d, fit error max %.2e m\n'
            % (a.angle, keep['mpol'], keep['ntor'], keep['max_m']))
    for r, z in zip(keep['rbc'], [{'value': 0.0}] + keep['zbs']):
        f.write('RBC(%d,%d) = %.16e  ZBS(%d,%d) = %.16e\n'
                % (r['n'], r['m'], r['value'], r['n'], r['m'], z['value']))
