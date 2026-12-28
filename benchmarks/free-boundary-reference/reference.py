#!/usr/bin/env python3
"""Exact vacuum free boundary of a coil set, VMEC inputs for it, and the
distance of a VMEC boundary from it.

In vacuum with zero plasma current the free boundary is the flux surface of
the coil field that encloses the prescribed toroidal flux. It is traced here
by RK4 in the toroidal angle and fitted in straight-field-line angles.

Subcommands (all write or read .npz/.nc files given on the command line):
  mgrid   COILS NFP OUT --box rmin rmax zmin zmax [--n 201] [--planes 36]
  scan    COILS NFP OUT --r r0 r1 n [--transits 400]
  trace   COILS NFP R0 OUT [--transits 300]
  fit     LINE NFP OUT --iota guess [--mpol 28 --ntor 14]
  flux    COILS SURFACE AXIS_R
  inputs  SURFACE NFP PHIEDGE MPOL NTOR DIR [--mgrid FILE] [--pressure P0] [--start M]
  compare SURFACE WOUT [WOUT ...]

COILS is a simsopt BiotSavart JSON, the sources.txt of
free-boundary-exact/virtual_casing.py or a MAKEGRID coils file, fitted by
simsopt's load_coils_from_makegrid_file at Fourier order 40. Needs numpy,
simsopt and netCDF4; h5py for VMEC++ output.
"""
import argparse
import json
import os

import numpy as np


class Sources:
    """Point sources and z-axis wire of free-boundary-exact/virtual_casing.py."""

    def __init__(self, path):
        self.wire = float(open(path).readline().split()[1])
        self.y = np.loadtxt(path, skiprows=1)

    def set_points(self, x):
        self.x = x

    def B(self):
        x = self.x
        b = self.wire*np.c_[-x[:, 1], x[:, 0], 0*x[:, 0]]/(x[:, 0]**2 + x[:, 1]**2)[:, None]
        for i in range(0, len(x), 256):
            r = x[i:i + 256, None] - self.y[None, :, :3]
            b[i:i + 256] += np.einsum('ijk,ij->ik', r, self.y[:, 3]*np.sum(r*r, 2)**-1.5)
        return b


def coils(path):
    if path.endswith('sources.txt'):
        return Sources(path)
    if path.endswith('.json'):
        from simsopt import load
        return load(path)
    from simsopt.field import BiotSavart, load_coils_from_makegrid_file
    return BiotSavart(load_coils_from_makegrid_file(path, order=40, ppp=20))


def cyl_field(bs, R, phi, Z):
    bs.set_points(np.c_[R*np.cos(phi), R*np.sin(phi), Z])
    B = bs.B()
    c, s = np.cos(phi), np.sin(phi)
    return B[:, 0]*c + B[:, 1]*s, -B[:, 0]*s + B[:, 1]*c, B[:, 2]


def rk4_lines(bs, R0, nturn, nstep=720, keep_all=False):
    """Field lines from (R0, Z=0, phi=0); sections every half field period
    are returned by the caller from the full record or the section list."""
    def rhs(phi, y):
        R, Z = y[0::2], y[1::2]
        BR, Bp, BZ = cyl_field(bs, R, np.full_like(R, phi), Z)
        out = np.empty_like(y)
        out[0::2] = R*BR/Bp
        out[1::2] = R*BZ/Bp
        return out
    h = 2*np.pi/nstep
    y = np.zeros(2*len(R0))
    y[0::2] = R0
    rec = []
    phi = 0.0
    for _ in range(nturn*nstep):
        rec.append(y.copy())
        k1 = rhs(phi, y)
        k2 = rhs(phi + h/2, y + h/2*k1)
        k3 = rhs(phi + h/2, y + h/2*k2)
        k4 = rhs(phi + h, y + h*k3)
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        phi += h
    return np.array(rec), h


def cmd_mgrid(a):
    import netCDF4
    bs = coils(a.coils)
    n, kp, nfp = a.n, a.planes, a.nfp
    rmin, rmax, zmin, zmax = a.box
    Rg, Zg = np.linspace(rmin, rmax, n), np.linspace(zmin, zmax, n)
    RR, ZZ = np.meshgrid(Rg, Zg)
    br = np.zeros((kp, n, n)); bp = br.copy(); bz = br.copy()
    for l in range(kp):
        phi = 2*np.pi*l/(nfp*kp)
        f = cyl_field(bs, RR.ravel(), np.full(RR.size, phi), ZZ.ravel())
        br[l], bp[l], bz[l] = (x.reshape(n, n) for x in f)
    d = netCDF4.Dataset(a.out, 'w')
    for k, v in dict(stringsize=30, external_coil_groups=1, dim_00001=1,
                     external_coils=1, rad=n, zee=n, phi=kp).items():
        d.createDimension(k, v)
    for k, v in dict(ir=n, jz=n, kp=kp, nfp=nfp, nextcur=1).items():
        d.createVariable(k, 'i4')[...] = v
    for k, v in dict(rmin=rmin, rmax=rmax, zmin=zmin, zmax=zmax).items():
        d.createVariable(k, 'f8')[...] = v
    d.createVariable('coil_group', 'S1', ('external_coil_groups', 'stringsize'))
    d.createVariable('mgrid_mode', 'S1', ('dim_00001',))[:] = np.array([b'R'])
    d.createVariable('raw_coil_cur', 'f8', ('external_coils',))[:] = [1.0]
    for name, x in dict(br=br, bp=bp, bz=bz, ar=0*br, ap=0*br, az=0*br).items():
        d.createVariable(f'{name}_001', 'f8', ('phi', 'zee', 'rad'))[:] = x
    d.close()


def cmd_scan(a):
    bs = coils(a.coils)
    R0 = np.linspace(*a.r[:2], int(a.r[2]))
    rec, _ = rk4_lines(bs, R0, a.transits)
    q = 720//(2*a.nfp)
    np.savez(a.out, R0=R0, sections=rec[::q])


def cmd_trace(a):
    bs = coils(a.coils)
    rec, h = rk4_lines(bs, np.array([a.r0]), a.transits)
    np.savez(a.out, line=rec, h=h)


def cmd_fit(a):
    from scipy.optimize import minimize_scalar
    z = np.load(a.line)
    L, h = z['line'], float(z['h'])
    phi = np.arange(len(L))*h
    ms, ns = [], []
    for m in range(a.mpol + 1):
        for n in range(-a.ntor, a.ntor + 1):
            if m == 0 and n < 0:
                continue
            ms.append(m); ns.append(a.nfp*n)
    ms, ns = np.array(ms), np.array(ns)
    sub = slice(None, None, 7)

    def fit(iota, full=False):
        A = np.outer(iota*phi[sub], ms) - np.outer(phi[sub], ns)
        rc = np.linalg.lstsq(np.cos(A), L[sub, 0], rcond=None)[0]
        zs = np.linalg.lstsq(np.sin(A)[:, 1:], L[sub, 1], rcond=None)[0]
        res = np.sqrt(np.mean((np.cos(A) @ rc - L[sub, 0])**2
                              + (np.sin(A)[:, 1:] @ zs - L[sub, 1])**2))
        return (rc, np.r_[0, zs], res) if full else res
    g = a.iota
    r = minimize_scalar(fit, bracket=(g - 0.01, g, g + 0.01), tol=1e-10)
    rc, zs, res = fit(r.x, True)
    print(f'iota {r.x:.6f}  fit rms {res:.2e} m')
    np.savez(a.out, xm=ms, xn=ns, rc=rc, zs=zs, iota=r.x)


def cmd_flux(a):
    bs = coils(a.coils)
    z = np.load(a.surface)
    th = np.linspace(0, 2*np.pi, 2000, endpoint=False)
    A = np.outer(th, z['xm'])
    P = np.c_[np.cos(A) @ z['rc'], np.sin(A) @ z['zs']]
    c = np.array([a.axis_r, 0.0])
    xg, wg = np.polynomial.legendre.leggauss(10)
    s, ws = (xg + 1)/2, wg/2
    pts, w = [], []
    for p, q in zip(P, np.roll(P, -1, 0)):
        J = abs((p[0] - c[0])*(q[1] - c[1]) - (q[0] - c[0])*(p[1] - c[1]))
        for u, wu in zip(s, ws):
            for v, wv in zip(s, ws):
                pts.append(c + u*(p - c) + u*v*(q - p)); w.append(wu*wv*J*u)
    pts = np.array(pts)
    _, Bp, _ = cyl_field(bs, pts[:, 0], np.zeros(len(pts)), pts[:, 1])
    # signed along +phi: VMEC needs PHIEDGE with the sign of B_phi
    print(f'toroidal flux {Bp @ np.array(w):.8f} Wb')


def cmd_inputs(a):
    z = np.load(a.surface)
    keep = [(int(m), int(n)//a.nfp, float(r), float(zz))
            for m, n, r, zz in zip(z['xm'], z['xn'], z['rc'], z['zs'])
            if m < a.mpol and abs(n)//a.nfp <= a.ntor
            and (a.start is None or max(m, abs(n)//a.nfp) <= a.start)]
    os.makedirs(a.dir, exist_ok=True)
    mg = os.path.basename(a.mgrid)
    lines = ['&INDATA', ' LFREEB = T', f" MGRID_FILE = '{mg}'", ' EXTCUR(1) = 1.0',
             ' NVACSKIP = 6', f' NFP = {a.nfp}', f' MPOL = {a.mpol}', f' NTOR = {a.ntor}',
             f' NZETA = {a.nzeta}', ' NS_ARRAY = 16 51 101', ' FTOL_ARRAY = 1e-11 1e-11 1e-11',
             ' NITER_ARRAY = 100000 100000 100000', ' NSTEP = 200', ' DELT = 0.7', ' TCON0 = 1.0',
             f' PHIEDGE = {a.phiedge!r}', ' GAMMA = 0.0', ' PRES_SCALE = 1.0',
             f' AM = {a.pressure!r} {-2*a.pressure!r} {a.pressure!r}',
             ' NCURR = 1', ' CURTOR = 0.0', ' AC = 0.0', ' LASYM = F']
    lines += [f' RBC({n},{m}) = {r!r}' for m, n, r, _ in keep]
    lines += [f' ZBS({n},{m}) = {zz!r}' for m, n, _, zz in keep if m > 0 or n > 0]
    lines.append('/')
    open(os.path.join(a.dir, 'input.case'), 'w').write('\n'.join(lines) + '\n')
    j = dict(lasym=False, nfp=a.nfp, mpol=a.mpol, ntor=a.ntor, ntheta=0, nzeta=a.nzeta,
             ns_array=[16, 51, 101], ftol_array=[1e-11]*3, niter_array=[100000]*3,
             delt=0.7, tcon0=1.0, aphi=[1.0], phiedge=a.phiedge, nstep=200,
             pmass_type='power_series', am=[a.pressure, -2*a.pressure, a.pressure], pres_scale=1.0, adiabatic_index=0.0,
             spres_ped=1.0, ncurr=1, pcurr_type='power_series', ac=[0.0], curtor=0.0,
             bloat=1.0, lfreeb=True, mgrid_file=mg, extcur=[1.0], nvacskip=6,
             lforbal=False, free_boundary_method='nestor',
             rbc=[dict(n=n, m=m, value=r) for m, n, r, _ in keep],
             zbs=[dict(n=n, m=m, value=zz) for m, n, _, zz in keep])
    json.dump(j, open(os.path.join(a.dir, 'in.json'), 'w'))


def boundary(path):
    """(xm, xn, rmnc, zmns, lmns) of the last surface of a wout (.nc) or
    VMEC++ output (.h5); lambda extrapolated from the half grid for .nc."""
    if path.endswith('.h5'):
        import h5py
        w = h5py.File(path)['wout']
        xm = w['xm'][()]
        g = lambda x: x[:, -1] if x.shape[0] == len(xm) else x[-1]
        return xm, w['xn'][()], g(w['rmnc'][()]), g(w['zmns'][()]), g(w['lmns_full'][()])
    import netCDF4
    d = netCDF4.Dataset(path)
    v = lambda k: np.array(d[k][:])
    return (v('xm'), v('xn'), v('rmnc')[-1], v('zmns')[-1],
            1.5*v('lmns')[-1] - 0.5*v('lmns')[-2])


def cmd_compare(a):
    z = np.load(a.surface)
    ref = (z['xm'], z['xn'], z['rc'], z['zs'], 0*z['rc'])
    iota = float(z['iota'])
    nt, nz = 128, 64
    ts = np.linspace(0, 2*np.pi, nt, endpoint=False)
    nfp_period = 2*np.pi/max(1, np.gcd.reduce(np.abs(z['xn'][z['xn'] != 0]).astype(int)))
    ph = np.linspace(0, nfp_period, nz, endpoint=False)
    TS, PH = np.meshgrid(ts, ph, indexing='ij')

    def ev(b, th, phi, k):
        A = th[..., None]*b[0] - phi[..., None]*b[1]
        return (np.cos(A)*b[k]).sum(-1) if k == 2 else (np.sin(A)*b[k]).sum(-1)

    def pos(b, th, phi):
        R, Z = ev(b, th, phi, 2), ev(b, th, phi, 3)
        return np.stack([R*np.cos(phi), R*np.sin(phi), Z], -1)
    h = 1e-5
    XA = pos(ref, TS, PH)
    n = np.cross((pos(ref, TS + h, PH) - pos(ref, TS - h, PH))/(2*h),
                 (pos(ref, TS, PH + h) - pos(ref, TS, PH - h))/(2*h))
    n /= np.linalg.norm(n, axis=-1, keepdims=True)
    for path in a.wout:
        b = boundary(path)
        th = TS.copy()
        for _ in range(50):
            th = TS - ev(b, th, PH, 4)
        p, d = PH.copy(), np.zeros_like(PH)
        for _ in range(30):
            F = pos(b, th, p) - XA - d[..., None]*n
            J = np.stack([(pos(b, th + h, p) - pos(b, th - h, p))/(2*h),
                          (pos(b, th, p + h) - pos(b, th, p - h))/(2*h), -n], -1)
            s = np.linalg.solve(J, -F[..., None])[..., 0]
            th += s[..., 0]; p += s[..., 1]; d += s[..., 2]
        D = 2*np.abs(np.fft.fft2(d))/d.size
        m = np.fft.fftfreq(nt, 1/nt).astype(int)
        k = np.fft.fftfreq(nz, 1/nz).astype(int)*int(round(2*np.pi/nfp_period))
        top = []
        for i, j in np.dstack(np.unravel_index(np.argsort(-D.ravel()), D.shape))[0]:
            mm, nn = m[i], -k[j]
            if mm < 0 or (mm == 0 and nn < 0):
                mm, nn = -mm, -nn
            if (mm, nn) not in [t[:2] for t in top]:
                top.append((mm, nn, D[i, j]))
            if len(top) == 3:
                break
        modes = ', '.join(f'({mm},{nn}) {x*1e3:.2f} mm [m iota - n {mm*iota - nn:+.3f}]'
                          for mm, nn, x in top)
        print(f'{path}: max {np.abs(d).max()*1e3:.2f} mm, rms {np.sqrt((d**2).mean())*1e3:.2f} mm; {modes}')


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = p.add_subparsers(dest='cmd', required=True)
    q = sp.add_parser('mgrid'); q.add_argument('coils'); q.add_argument('nfp', type=int)
    q.add_argument('out'); q.add_argument('--box', type=float, nargs=4, required=True)
    q.add_argument('--n', type=int, default=201); q.add_argument('--planes', type=int, default=36)
    q = sp.add_parser('scan'); q.add_argument('coils'); q.add_argument('nfp', type=int)
    q.add_argument('out'); q.add_argument('--r', type=float, nargs=3, required=True)
    q.add_argument('--transits', type=int, default=400)
    q = sp.add_parser('trace'); q.add_argument('coils'); q.add_argument('nfp', type=int)
    q.add_argument('r0', type=float); q.add_argument('out')
    q.add_argument('--transits', type=int, default=300)
    q = sp.add_parser('fit'); q.add_argument('line'); q.add_argument('nfp', type=int)
    q.add_argument('out'); q.add_argument('--iota', type=float, required=True)
    q.add_argument('--mpol', type=int, default=28); q.add_argument('--ntor', type=int, default=14)
    q = sp.add_parser('flux'); q.add_argument('coils'); q.add_argument('surface')
    q.add_argument('axis_r', type=float)
    q = sp.add_parser('inputs'); q.add_argument('surface'); q.add_argument('nfp', type=int)
    q.add_argument('phiedge', type=float); q.add_argument('mpol', type=int)
    q.add_argument('ntor', type=int); q.add_argument('dir')
    q.add_argument('--mgrid', default='mgrid.nc'); q.add_argument('--nzeta', type=int, default=36)
    q.add_argument('--pressure', type=float, default=0.0, help='p0 of p = p0 (1 - s)^2 in Pa')
    q.add_argument('--start', type=int, help='largest m and |n| of the start boundary (default: all of SURFACE)')
    q = sp.add_parser('compare'); q.add_argument('surface'); q.add_argument('wout', nargs='+')
    a = p.parse_args()
    globals()['cmd_' + a.cmd](a)


if __name__ == '__main__':
    main()
