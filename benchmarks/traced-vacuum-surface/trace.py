"""Steps 2-4: field lines, magnetic axis and the flux surface enclosing phiedge.

usage:
  trace.py conv MGRID COILS I1 I2 ...                   tolerance ladder of the map
  trace.py scan MGRID COILS I1 I2 ... --scan R0 R1 N     flux, iota, smoothness per line
  trace.py run  MGRID COILS I1 I2 ... --phiedge F --out DIR [--tol --nper --field]
Toroidal flux through the plane phi = 0: Phi = int B_phi dR dZ, signed, so a
negative phiedge needs B_phi < 0 inside the surface.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from field import Mgrid, Coils

NPLANE = 64      # planes per period, as in MILCA's export
NANGLE = 1024    # resampled points per plane


def make_field(a):
    if a.field == 'coils':
        c = Coils(a.coils, {g + 1: I for g, I in enumerate(a.extcur)})
        return c.B, Mgrid(a.mgrid, a.extcur).nfp
    m = Mgrid(a.mgrid, a.extcur, order=int(a.field[-1]))
    return m.B, m.nfp


class Tracer:
    def __init__(self, B, nfp, tol):
        self.B, self.nfp, self.tol = B, nfp, tol
        self.period = 2 * np.pi / nfp

    def rhs(self, phi, y):
        n = y.size // 2
        R, Z = y[:n], y[n:]
        br, bp, bz = self.B(R, np.full(n, phi), Z)
        return np.concatenate([R * br / bp, R * bz / bp])

    def trace(self, R0, Z0, nper, nplane=1):
        """R, Z of shape (nper*nplane+1, n) at phi = j*period/nplane."""
        R0, Z0 = np.atleast_1d(R0).astype(float), np.atleast_1d(Z0).astype(float)
        t = np.arange(nper * nplane + 1) * self.period / nplane
        s = solve_ivp(self.rhs, (0, t[-1]), np.r_[R0, Z0], method='DOP853',
                      rtol=self.tol, atol=self.tol, t_eval=t)
        if s.status != 0:
            raise RuntimeError(s.message)
        n = R0.size
        return s.y[:n].T, s.y[n:].T


def find_axis(tr, R0, Z0):
    x = np.array([R0, Z0])
    d = 1e-5
    for it in range(20):
        Rs = x[0] + np.array([0, d, -d, 0, 0])
        Zs = x[1] + np.array([0, 0, 0, d, -d])
        R, Z = tr.trace(Rs, Zs, 1)
        F = np.array([R[-1, 0], Z[-1, 0]]) - x
        J = np.array([[R[-1, 1] - R[-1, 2], R[-1, 3] - R[-1, 4]],
                      [Z[-1, 1] - Z[-1, 2], Z[-1, 3] - Z[-1, 4]]]) / (2 * d) - np.eye(2)
        x = x - np.linalg.solve(J, F)
        if np.max(np.abs(F)) < 1e-10:
            break
    return x, float(np.max(np.abs(F))), it, J + np.eye(2)


def polar(R, Z, Ra, Za):
    th = np.mod(np.arctan2(Z - Za, R - Ra), 2 * np.pi)
    o = np.argsort(th)
    return th[o], np.hypot(R - Ra, Z - Za)[o], o


def rho_spline(th, rho):
    return CubicSpline(np.r_[th, th[0] + 2 * np.pi], np.r_[rho, rho[0]], bc_type='periodic')


GL = np.polynomial.legendre.leggauss(24)


def flux(B, phi, R, Z, Ra, Za, nth=1024):
    """Signed int B_phi dR dZ over the region bounded by the points (star about the axis)."""
    th, rho, _ = polar(R, Z, Ra, Za)
    sp = rho_spline(th, rho)
    t = 2 * np.pi * np.arange(nth) / nth
    rb = sp(t)
    x, w = GL
    r = 0.5 * rb[:, None] * (x[None] + 1)
    bp = B(Ra + r * np.cos(t)[:, None], np.full(r.shape, phi), Za + r * np.sin(t)[:, None])[1]
    return float(np.sum(0.5 * rb * np.sum(w[None] * bp * r, axis=1)) * 2 * np.pi / nth)


def flux_A(A, phi, R, Z, Ra, Za, nth=4096):
    """Same flux from the mgrid vector potential: -closed int (A_R dR + A_Z dZ), counter-clockwise."""
    th, rho, _ = polar(R, Z, Ra, Za)
    sp = rho_spline(th, rho)
    t = 2 * np.pi * np.arange(nth) / nth
    r, dr = sp(t), sp(t, 1)
    Rc, Zc = Ra + r * np.cos(t), Za + r * np.sin(t)
    dR, dZ = dr * np.cos(t) - r * np.sin(t), dr * np.sin(t) + r * np.cos(t)
    a = A(Rc, np.full(nth, phi), Zc)
    return float(-np.sum(a[0] * dR + a[2] * dZ) * 2 * np.pi / nth)


def birkhoff_rotation(R, Z, Ra, Za):
    """Weighted Birkhoff average of the per-period poloidal rotation (turns)."""
    th = np.arctan2(Z - Za, R - Ra)
    d = np.mod(np.diff(th) + np.pi, 2 * np.pi) - np.pi
    n = d.size
    t = (np.arange(n) + 0.5) / n
    w = np.exp(-1 / (t * (1 - t)))
    return float(np.sum(w * d) / np.sum(w) / (2 * np.pi))


def smoothness(R, Z, Ra, Za, mmax=60):
    """Max deviation of rho(theta) from a least-squares Fourier series: points
    off one smooth star-shaped curve (islands, chaos, wrong order) show up here."""
    th, rho, _ = polar(R, Z, Ra, Za)
    m = np.arange(mmax + 1)
    M = np.concatenate([np.cos(np.outer(th, m)), np.sin(np.outer(th, m[1:]))], axis=1)
    c = np.linalg.lstsq(M, rho, rcond=None)[0]
    return float(np.max(np.abs(M @ c - rho)))


_W = {}


def _init(a):
    B, nfp = make_field(a)
    _W['tr'] = Tracer(B, nfp, a.tol)
    _W['B'] = B


def _line(job):
    r, nper, Ra, Za = job
    tr = _W['tr']
    try:
        R, Z = tr.trace(Ra + r, Za, nper)
    except (ValueError, RuntimeError) as e:
        return r, None, None, None, str(e)
    R, Z = R[:-1, 0], Z[:-1, 0]
    return (r, flux(_W['B'], 0.0, R, Z, Ra, Za), birkhoff_rotation(R, Z, Ra, Za),
            smoothness(R, Z, Ra, Za), None)


def near_rationals(rot, qmax=50):
    out = []
    for q in range(1, qmax + 1):
        p = round(rot * q)
        out.append((abs(rot - p / q), '%d/%d' % (p, q)))
    out = sorted(set(out))
    return [(s, float(d)) for d, s in out[:4]]


def cmd_conv(a):
    B, nfp = make_field(a)
    ref = None
    for tol in (1e-9, 5e-10, 1e-10, 5e-11, 1e-11, 5e-12, 1e-12, 5e-13):
        tr = Tracer(B, nfp, tol)
        t0 = time.time()
        R, Z = tr.trace(a.r0, 0.0, a.nper)
        x = np.array([R[-1, 0], Z[-1, 0]])
        msg = ''
        if ref is not None:
            msg = 'change vs previous tol %.2e m' % np.max(np.abs(x - ref))
        print('tol %.0e: R %.12f Z %.12f after %d periods, %.1f s  %s'
              % (tol, x[0], x[1], a.nper, time.time() - t0, msg))
        ref = x


def cmd_scan(a):
    B, nfp = make_field(a)
    ax = find_axis(Tracer(B, nfp, a.tol), a.axis_guess, 0.0)[0]
    rs = np.linspace(a.scan[0], a.scan[1], int(a.scan[2]))
    with ProcessPoolExecutor(8, initializer=_init, initargs=(a,)) as ex:
        for r, fl, rot, sm, err in ex.map(_line, [(r, a.nscan, ax[0], ax[1]) for r in rs]):
            print('r %.5f flux %.9f iota %.8f rotation/period %.8f smoothness %.2e m %s'
                  % (r, fl, nfp * rot, rot, sm, err or ''), flush=True)


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    log = {'args': vars(a)}
    B, nfp = make_field(a)
    tr = Tracer(B, nfp, a.tol)
    t0 = time.time()
    ax, res, it, M = find_axis(tr, a.axis_guess, 0.0)
    log['axis'] = {'R': ax[0], 'Z': ax[1], 'residual_m': res, 'newton_iterations': it,
                   'trace_M': float(np.trace(M)), 'det_M': float(np.linalg.det(M))}
    # on-axis rotation per period from the eigenvalues of the linearised map
    log['axis']['iota_axis'] = float(nfp * np.arccos(np.trace(M) / 2) / (2 * np.pi))
    print('axis', log['axis'], '%.0f s' % (time.time() - t0), flush=True)
    Ra_pl, Za_pl = tr.trace(ax[0], ax[1], 1, NPLANE)
    Ra_pl, Za_pl = Ra_pl[:-1, 0], Za_pl[:-1, 0]

    rs = np.linspace(a.scan[0], a.scan[1], int(a.scan[2]))
    if a.bracket:
        rs = np.array(a.bracket)
    with ProcessPoolExecutor(min(8, rs.size), initializer=_init, initargs=(a,)) as ex:
        scan = list(ex.map(_line, [(r, a.nscan, ax[0], ax[1]) for r in rs]))
    log['scan'] = [{'r': s[0], 'flux': s[1], 'iota': None if s[2] is None else nfp * s[2],
                    'smooth_m': s[3], 'error': s[4]} for s in scan]
    for s in log['scan']:
        print('scan r %.4f flux %s iota %s smoothness %s %s' % (
            s['r'], s['flux'], s['iota'], s['smooth_m'], s['error'] or ''), flush=True)
    good = [s for s in scan if s[1] is not None]
    lo = max([s for s in good if abs(s[1]) < abs(a.phiedge)], key=lambda s: s[0])
    hi = min([s for s in good if abs(s[1]) > abs(a.phiedge)], key=lambda s: s[0])
    _init(a)

    def f(r):
        fl = _line((r, a.nroot, ax[0], ax[1]))[1]
        print('  root r %.12f flux %.12e' % (r, fl), flush=True)
        return fl - a.phiedge
    rstar = brentq(f, lo[0], hi[0], xtol=1e-9, rtol=1e-14)
    log['r_star'] = rstar
    print('r* %.12f m, R start %.12f m' % (rstar, ax[0] + rstar), flush=True)

    R, Z = tr.trace(ax[0] + rstar, ax[1], a.nper, NPLANE)
    R, Z = R[:-1, 0].reshape(a.nper, NPLANE), Z[:-1, 0].reshape(a.nper, NPLANE)
    rot = birkhoff_rotation(R[:, 0], Z[:, 0], ax[0], ax[1])
    rot2 = birkhoff_rotation(R[:a.nper // 2, 0], Z[:a.nper // 2, 0], ax[0], ax[1])
    phis = np.arange(NPLANE) * tr.period / NPLANE
    fl = [flux(B, phis[j], R[:, j], Z[:, j], Ra_pl[j], Za_pl[j]) for j in range(0, NPLANE, 16)]
    log['surface'] = {
        'iota': nfp * rot, 'iota_half_line': nfp * rot2, 'rotation_per_period': rot,
        'near_rationals_per_period': near_rationals(rot),
        'flux_planes_0_16_32_48': fl,
        'smoothness_m_planes_0_16_32_48': [smoothness(R[:, j], Z[:, j], Ra_pl[j], Za_pl[j])
                                           for j in range(0, NPLANE, 16)],
    }
    if a.field != 'coils':
        m = Mgrid(a.mgrid, a.extcur, order=int(a.field[-1]))
        log['surface']['flux_from_A_phi0'] = flux_A(m.A, 0.0, R[:, 0], Z[:, 0], ax[0], ax[1])
    print(json.dumps(log['surface'], indent=1), flush=True)

    th = 2 * np.pi * np.arange(NANGLE) / NANGLE
    with open(os.path.join(a.out, 'surface_s1.00.txt'), 'w') as fo:
        fo.write('# phi angle R Z |B|\n')
        for j in range(NPLANE):
            t, rho, _ = polar(R[:, j], Z[:, j], Ra_pl[j], Za_pl[j])
            rb = rho_spline(t, rho)(th)
            Rs, Zs = Ra_pl[j] + rb * np.cos(th), Za_pl[j] + rb * np.sin(th)
            b = np.linalg.norm(B(Rs, np.full(NANGLE, phis[j]), Zs), axis=0)
            for q in range(NANGLE):
                fo.write('%24.16e%24.16e%24.16e%24.16e%24.16e\n' % (phis[j], th[q], Rs[q], Zs[q], b[q]))
    with open(os.path.join(a.out, 'axis.txt'), 'w') as fo:
        fo.write('# phi R Z\n')
        for j in range(NPLANE):
            fo.write('%24.16e%24.16e%24.16e\n' % (phis[j], Ra_pl[j], Za_pl[j]))
    np.savez(os.path.join(a.out, 'poincare.npz'), R=R, Z=Z, phi=phis, Raxis=Ra_pl, Zaxis=Za_pl,
             nfp=nfp, iota=nfp * rot)
    log['seconds'] = time.time() - t0
    json.dump(log, open(os.path.join(a.out, 'run.json'), 'w'), indent=1, default=float)
    print('done %.0f s' % log['seconds'])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['conv', 'scan', 'run'])
    ap.add_argument('mgrid')
    ap.add_argument('coils')
    ap.add_argument('extcur', type=float, nargs='+')
    ap.add_argument('--field', default='mgrid3', choices=['mgrid3', 'mgrid5', 'coils'])
    ap.add_argument('--tol', type=float, default=1e-11)
    ap.add_argument('--phiedge', type=float, default=-0.035)
    ap.add_argument('--axis-guess', type=float, default=0.7566)
    ap.add_argument('--scan', type=float, nargs=3, default=[0.02, 0.18, 16])
    ap.add_argument('--nscan', type=int, default=200)
    ap.add_argument('--bracket', type=float, nargs=2, help='skip the scan: r below and above the root')
    ap.add_argument('--nroot', type=int, default=300)
    ap.add_argument('--nper', type=int, default=1000)
    ap.add_argument('--r0', type=float, default=0.88, help='conv: start R in m')
    ap.add_argument('--out')
    a = ap.parse_args()
    {'conv': cmd_conv, 'scan': cmd_scan, 'run': cmd_run}[a.cmd](a)
