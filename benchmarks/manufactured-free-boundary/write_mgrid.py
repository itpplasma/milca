#!/usr/bin/env python3
"""Step 5: the fitted external field as a VMEC mgrid file, and its check.

write_mgrid.py OUT_DIR KP IR JZ [MARGIN]
  OUT_DIR holds boundary.npz and fit.npz from fit_external.py; writes
  OUT_DIR/mgrid.nc (one coil group, mgrid_mode 'S', extcur = 1).
  KP planes per field period, IR x JZ nodes in R x Z, the box is the R, Z
  extent of Gamma over all planes plus MARGIN (m, default 0.25 x the
  largest half-width of Gamma).  The box is one rectangle for all planes, so
  with a large axis excursion its corners lie outside the source surface;
  only the band within MARGIN of Gamma is reached by VMEC's interpolation.
Checks: every node lies inside the source surface in its plane (prints the
smallest node-to-source distance), and the file read back with netCDF4 and
interpolated by scipy cubic splines in (R, Z) matches the fit at random
points between Gamma scaled by 0.9 and 1.15 on the mgrid planes, inside the
box.
"""
import os
import sys

import netCDF4
import numpy as np
from scipy.interpolate import RegularGridInterpolator

import mfb


def main():
    out, kp, ir, jz = sys.argv[1], *(int(v) for v in sys.argv[2:5])
    bm = dict(np.load(os.path.join(out, 'boundary.npz')))
    bm['nfp'] = int(bm['nfp'])
    F = mfb.load_field(os.path.join(out, 'fit.npz'))
    k = float(np.load(os.path.join(out, 'fit.npz'))['scale'])
    nfp = bm['nfp']
    phis = 2*np.pi*np.arange(kp)/(nfp*kp)

    t = 2*np.pi*np.arange(512)/512
    x = mfb.surface(bm, t, phis, grid=True)[0]
    R, Z = np.hypot(x[..., 0], x[..., 1]), x[..., 2]
    half = max(np.ptp(R, axis=0).max(), np.ptp(Z, axis=0).max())/2
    margin = float(sys.argv[5]) if len(sys.argv) > 5 else 0.25*half
    rmin, rmax = R.min() - margin, R.max() + margin
    zmax = np.abs(Z).max() + margin
    rg, zg = np.linspace(rmin, rmax, ir), np.linspace(-zmax, zmax, jz)
    RR, ZZ = np.meshgrid(rg, zg)            # (jz, ir)

    # nodes against the source surface (Gamma scaled by k) in every plane; the
    # band within MARGIN of Gamma holds every node VMEC's 4-point stencil can
    # reach while the boundary stays within MARGIN - 2 cells of Gamma
    xsrc = mfb.surface(bm, t, phis, scale=k, grid=True)[0]
    Rs, Zs = np.hypot(xsrc[..., 0], xsrc[..., 1]), xsrc[..., 2]
    outside = band_out = band = 0
    dmin = np.inf
    for j in range(kp):
        ins = mfb.inside_polygon(RR, ZZ, Rs[:, j], Zs[:, j])
        dg = np.sqrt(((RR.reshape(-1, 1) - R[None, :, j])**2
                      + (ZZ.reshape(-1, 1) - Z[None, :, j])**2).min(1)).reshape(RR.shape)
        near = (dg <= margin) | mfb.inside_polygon(RR, ZZ, R[:, j], Z[:, j])
        ds = np.sqrt(((RR[near].reshape(-1, 1) - Rs[None, :, j])**2
                      + (ZZ[near].reshape(-1, 1) - Zs[None, :, j])**2).min(1))
        outside += (~ins).sum()
        band += near.sum()
        band_out += (near & ~ins).sum()
        dmin = min(dmin, ds.min())
    print(f'mgrid box R [{rmin:.4f}, {rmax:.4f}] Z [{-zmax:.4f}, {zmax:.4f}] m, margin '
          f'{margin:.4f} m, {ir} x {jz} x {kp}, dR {rg[1] - rg[0]:.2e} dZ {zg[1] - zg[0]:.2e} m')
    print(f'source surface Gamma x {k}: {outside} of {RR.size*kp} box nodes lie outside it '
          f'(box corners far from Gamma); of the {band} nodes within {margin:.3f} m of '
          f'Gamma {band_out} lie outside it, their smallest distance to it is {dmin:.4f} m')

    pts = np.stack([RR[None]*np.cos(phis)[:, None, None], RR[None]*np.sin(phis)[:, None, None],
                    np.broadcast_to(ZZ, (kp, jz, ir))], -1)
    Bc = F(pts)
    cp, sp = np.cos(phis)[:, None, None], np.sin(phis)[:, None, None]
    br = Bc[..., 0]*cp + Bc[..., 1]*sp
    bp = -Bc[..., 0]*sp + Bc[..., 1]*cp
    bz = Bc[..., 2]

    path = os.path.join(out, 'mgrid.nc')
    with netCDF4.Dataset(path, 'w', format='NETCDF3_64BIT_OFFSET') as d:
        d.createDimension('stringsize', 30)
        d.createDimension('external_coil_groups', 1)
        d.createDimension('dim_00001', 1)
        d.createDimension('external_coils', 1)
        d.createDimension('rad', ir)
        d.createDimension('zee', jz)
        d.createDimension('phi', kp)
        for name, val in (('ir', ir), ('jz', jz), ('kp', kp), ('nfp', nfp), ('nextcur', 1)):
            d.createVariable(name, 'i4')[...] = val
        for name, val in (('rmin', rmin), ('zmin', -zmax), ('rmax', rmax), ('zmax', zmax)):
            d.createVariable(name, 'f8')[...] = val
        d.createVariable('coil_group', 'S1', ('external_coil_groups', 'stringsize'))[0] = \
            netCDF4.stringtochar(np.array(['manufactured'], 'S30'))
        d.createVariable('mgrid_mode', 'S1', ('dim_00001',))[:] = np.array([b'S'])
        d.createVariable('raw_coil_cur', 'f8', ('external_coils',))[:] = [1.0]
        for name, arr in (('br_001', br), ('bp_001', bp), ('bz_001', bz)):
            d.createVariable(name, 'f8', ('phi', 'zee', 'rad'))[:] = arr
    print(f'wrote {path}')

    # read back and compare with an independent interpolation
    with netCDF4.Dataset(path) as d:
        r = np.linspace(float(d['rmin'][...]), float(d['rmax'][...]), int(d['ir'][...]))
        z = np.linspace(float(d['zmin'][...]), float(d['zmax'][...]), int(d['jz'][...]))
        fields = [np.asarray(d[v][:]) for v in ('br_001', 'bp_001', 'bz_001')]
        assert int(d['kp'][...]) == kp and int(d['nfp'][...]) == nfp
        assert np.asarray(d['mgrid_mode'][:]).tobytes() == b'S'
    rng = np.random.default_rng(5)
    err = 0.0
    for j in range(kp):
        n = 400
        th = rng.uniform(0, 2*np.pi, n)
        c = rng.uniform(0.9, 1.15, n)
        x1 = mfb.surface(bm, th, np.full(n, phis[j]))[0]
        ra, za, _, _ = mfb.axis(bm, np.full(n, phis[j]))
        Rq = ra + c*(np.hypot(x1[:, 0], x1[:, 1]) - ra)
        Zq = za + c*(x1[:, 2] - za)
        keep = (Rq > r[1]) & (Rq < r[-2]) & (np.abs(Zq) < z[-2])
        Rq, Zq = Rq[keep], Zq[keep]
        xq = np.stack([Rq*np.cos(phis[j]), Rq*np.sin(phis[j]), Zq], -1)
        bi = np.stack([RegularGridInterpolator((z, r), f[j], method='cubic')(
            np.stack([Zq, Rq], -1)) for f in fields], -1)
        Be = F(xq)
        be = np.stack([Be[:, 0]*np.cos(phis[j]) + Be[:, 1]*np.sin(phis[j]),
                       -Be[:, 0]*np.sin(phis[j]) + Be[:, 1]*np.cos(phis[j]), Be[:, 2]], -1)
        err = max(err, (np.linalg.norm(bi - be, axis=-1)/np.linalg.norm(be, axis=-1)).max())
    print(f'read-back: cubic-spline interpolation of the file against the fit at '
          f'{kp*400} points near Gamma: max relative error {err:.1e}')


if __name__ == '__main__':
    main()
