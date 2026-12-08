"""Step 1: conventions and accuracy of the mgrid field and its interpolant.

usage: check_field.py MGRID COILS I1 I2 [--json OUT]
"""
import argparse
import json
import numpy as np
import netCDF4
from field import Mgrid, Coils, loop_B

ap = argparse.ArgumentParser()
ap.add_argument('mgrid')
ap.add_argument('coils')
ap.add_argument('extcur', type=float, nargs='+')
ap.add_argument('--json')
ap.add_argument('--points', help='poincare.npz of a traced surface: repeat the field '
                'checks on it and halfway to the axis')
ap.add_argument('--box', type=float, nargs=4, default=[0.60, 0.97, -0.25, 0.25],
                help='Rmin Rmax Zmin Zmax of the test region in m')
args = ap.parse_args()
rng = np.random.default_rng(1)
res = {}

with netCDF4.Dataset(args.mgrid) as ds:
    mode = ''.join(c.decode() for c in ds['mgrid_mode'][...].compressed())
    raw = np.asarray(ds['raw_coil_cur'][...])
    groups = [''.join(c.decode() for c in row.compressed()).strip() for row in ds['coil_group'][...]]
print('mgrid_mode', mode, 'raw_coil_cur', raw, 'groups', groups)
res['mgrid_mode'] = mode

# Biot-Savart self-test: loop by elliptic integrals vs inscribed polygon
P = np.array([[0.78, 0.0, 0.0], [0.65, 0.2, 0.15], [0.9, -0.3, -0.2], [0.3, 0.1, 0.4]])
a, z0, I = 1.268, 0.4635, -36.0
exact = loop_B(P, a, z0, I)
for n in (1000, 4000):
    t = 2 * np.pi * np.arange(n) / n
    nodes = np.stack([a * np.cos(t), a * np.sin(t), np.full(n, z0)], 1)
    c = Coils.__new__(Coils)
    c.A, c.Bn, c.I, c.loops = nodes, np.roll(nodes, -1, 0), np.full(n, I), []
    err = np.abs(c.B_xyz(P) - exact).max() / np.abs(exact).max()
    print('loop: elliptic vs %d-gon, max rel diff %.2e' % (n, err))
    res['loop_vs_polygon_%d' % n] = err

# mgrid nodes vs Biot-Savart of the coils file, per group, file currents
m1 = Mgrid(args.mgrid, [1.0] + [0.0] * (len(args.extcur) - 1))
R0, R1, Z0, Z1 = args.box
ii = np.flatnonzero((m1.r >= R0) & (m1.r <= R1))
jj = np.flatnonzero((m1.z >= Z0) & (m1.z <= Z1))
kp = m1.b_nodes.shape[1]
idx = (rng.integers(0, kp, 8000), rng.choice(jj, 8000), rng.choice(ii, 8000))
phin = 2 * np.pi * idx[0] / (m1.nfp * kp)
for g in range(len(args.extcur)):
    cur = [0.0] * len(args.extcur)
    cur[g] = 1.0
    mg = Mgrid(args.mgrid, cur)
    bm = mg.b_nodes[:, idx[0], idx[1], idx[2]]
    bs = Coils(args.coils, groups={g + 1}).B(m1.r[idx[2]], phin, m1.z[idx[1]])
    alpha = np.sum(bm * bs) / np.sum(bs * bs)
    err = np.max(np.linalg.norm(bm - bs, axis=0) / np.linalg.norm(bs, axis=0))
    print('group %d: mgrid / Biot-Savart(file currents) fit factor %.9f, max |dB|/|B| %.2e'
          % (g + 1, alpha, err))
    res['group%d_factor' % (g + 1)] = alpha
    res['group%d_node_err' % (g + 1)] = err

scale = {g + 1: args.extcur[g] for g in range(len(args.extcur))}
coils = Coils(args.coils, scale)
mg = Mgrid(args.mgrid, args.extcur)
b = mg.B(0.757, 0.0, 0.0)
print('total B at R=0.757 m, phi=0, Z=0: B_R %.5f B_phi %.5f B_Z %.5f T' % tuple(b))
res['Bphi_axis_guess'] = float(b[1])

# divergence of the interpolant and, as control of the estimator, of Biot-Savart
n = 4000
R = rng.uniform(R0, R1, n)
Z = rng.uniform(Z0, Z1, n)
ph = rng.uniform(0, 2 * np.pi / mg.nfp, n)
h = 1e-5


def div(f, R, ph, Z):
    dRBr = ((R + h) * f(R + h, ph, Z)[0] - (R - h) * f(R - h, ph, Z)[0]) / (2 * h)
    dBp = (f(R, ph + h / R, Z)[1] - f(R, ph - h / R, Z)[1]) / (2 * h / R)
    dBz = (f(R, ph, Z + h)[2] - f(R, ph, Z - h)[2]) / (2 * h)
    return (dRBr + dBp) / R + dBz


for name, f in (('interpolant', mg.B), ('Biot-Savart', coils.B)):
    d = np.abs(div(f, R, ph, Z)) / np.linalg.norm(f(R, ph, Z), axis=0)
    print('%s: |div B|/|B| rms %.2e max %.2e 1/m; times dR = %.0f mm: max %.2e'
          % (name, np.sqrt(np.mean(d ** 2)), d.max(), mg.dr * 1e3, d.max() * mg.dr))
    res['divB_rel_%s' % name] = [float(np.sqrt(np.mean(d ** 2))), float(d.max())]

# interpolant vs grid: built from every other node, evaluated at omitted nodes
for order in (3, 5):
    m2 = Mgrid(args.mgrid, args.extcur, order=order, stride=2)
    sel = (idx[0] % 2 == 1) & (idx[1] % 2 == 1) & (idx[2] % 2 == 1)
    k, j, i = (x[sel] for x in idx)
    truth = mg.b_nodes[:, k, j, i]
    got = m2.B(mg.r[i], 2 * np.pi * k / (mg.nfp * kp), mg.z[j])
    e = np.linalg.norm(got - truth, axis=0) / np.linalg.norm(truth, axis=0)
    print('order %d, half grid at omitted cell centres: |dB|/|B| rms %.2e max %.2e'
          % (order, np.sqrt(np.mean(e ** 2)), e.max()))
    res['halfgrid_order%d' % order] = [float(np.sqrt(np.mean(e ** 2))), float(e.max())]

# full-grid interpolant vs Biot-Savart at cell centres, and the nodes themselves
k, j, i = idx
rc, zc, pc = mg.r[i] + 0.5 * mg.dr, mg.z[j] + 0.5 * mg.dz, (k + 0.5) * mg.dphi
bs = coils.B(rc, pc, zc)
for order in (3, 5):
    m = Mgrid(args.mgrid, args.extcur, order=order)
    e = np.linalg.norm(m.B(rc, pc, zc) - bs, axis=0) / np.linalg.norm(bs, axis=0)
    print('order %d, full grid vs Biot-Savart at cell centres: |dB|/|B| rms %.2e max %.2e'
          % (order, np.sqrt(np.mean(e ** 2)), e.max()))
    res['bs_centres_order%d' % order] = [float(np.sqrt(np.mean(e ** 2))), float(e.max())]
bs = coils.B(mg.r[i], phin, mg.z[j])
e = np.linalg.norm(mg.b_nodes[:, k, j, i] - bs, axis=0) / np.linalg.norm(bs, axis=0)
print('mgrid nodes vs Biot-Savart: |dB|/|B| rms %.2e max %.2e' % (np.sqrt(np.mean(e ** 2)), e.max()))
res['bs_nodes'] = [float(np.sqrt(np.mean(e ** 2))), float(e.max())]

# stellarator symmetry of the interpolant: B_R odd, B_phi and B_Z even under (phi,Z)->(-phi,-Z)
b1, b2 = mg.B(R, ph, Z), mg.B(R, -ph, -Z)
s = np.abs(np.array([b1[0] + b2[0], b1[1] - b2[1], b1[2] - b2[2]])).max() / np.linalg.norm(b1, axis=0).min()
print('stellarator symmetry defect of the interpolant: %.2e of |B|' % s)
res['symmetry_defect'] = s
if args.points:
    pc = np.load(args.points)
    j = rng.integers(0, pc['R'].shape[1], 4000)
    k = rng.integers(0, pc['R'].shape[0], 4000)
    for frac in (1.0, 0.5):
        R = pc['Raxis'][j] + frac * (pc['R'][k, j] - pc['Raxis'][j])
        Z = pc['Zaxis'][j] + frac * (pc['Z'][k, j] - pc['Zaxis'][j])
        ph = pc['phi'][j]
        bs = coils.B(R, ph, Z)
        d = np.abs(div(mg.B, R, ph, Z)) / np.linalg.norm(bs, axis=0)
        line = 'surface x %.1f: |div B|/|B| rms %.2e max %.2e 1/m' % (frac, np.sqrt(np.mean(d ** 2)), d.max())
        res['surface%.1f_divB' % frac] = [float(np.sqrt(np.mean(d ** 2))), float(d.max())]
        for order in (3, 5):
            e = np.linalg.norm(Mgrid(args.mgrid, args.extcur, order=order).B(R, ph, Z) - bs, axis=0) \
                / np.linalg.norm(bs, axis=0)
            line += '; order %d vs Biot-Savart rms %.2e max %.2e' % (order, np.sqrt(np.mean(e ** 2)), e.max())
            res['surface%.1f_order%d_vs_bs' % (frac, order)] = [float(np.sqrt(np.mean(e ** 2))), float(e.max())]
        print(line)
if args.json:
    json.dump(res, open(args.json, 'w'), indent=1, default=float)
