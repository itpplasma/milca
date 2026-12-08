#!/usr/bin/env python3
"""Steps 2 and 4: boundary field, virtual casing, external-field fit.

fit_external.py WOUT OUT [k] [k2]
  WOUT  VMEC++ fixed-boundary output (.h5) of the finest ladder level.
  OUT   directory for boundary.npz, fit.npz (main fit, sources on Gamma
        scaled by k about the axis), fit2.npz (independent fit, scale k2).
Prints the B . n check, the linked current from two routes, the quadrature
ladder of the virtual-casing integral and the fit errors.
Resolution knobs (environment): MFB_QUAD="1024 2048" (quadrature grid theta,
phi per period of the fit data; the validation ladder runs from 1/4 to 2
times it), MFB_SRC="64 48" (source grid theta, phi per period; fit2 uses 8
more of each), MFB_COND (relative SVD cutoff, default 1e-12).
Results of the virtual-casing integrals are cached in OUT/vc.npz.
"""
import os
import sys

import numpy as np
import scipy.linalg

import mfb

S_FIT = [0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85]
S_VAL = [0.05, 0.35, 0.65, 0.75, 0.85, 0.9, 0.95]
C_OUT = [1.0, 1.1, 1.25, 1.5, 1.75]


def quadrature(bm, nt, npp):
    t, p = mfb.torus_grid(bm['nfp'], nt, npp, grid=True)
    xs, xt, xp = mfb.surface(bm, t, p, grid=True)
    nds = mfb.outward_area(xs, xt, xp, nt, bm['nfp']*npp)
    return xs, nds, mfb.boundary_field(bm, t, p, grid=True)


def surface_points(g, s_list, nt, npp, full, seed):
    """Points on flux surfaces, theta x phi grids shifted by a random offset;
    phi over half a period (full=False) or a full period."""
    rng = np.random.default_rng(seed)
    nfp = int(g['nfp'])
    pts = []
    for s in s_list:
        js = int(round(s*(g['ns'] - 1)))
        t0, p0 = rng.uniform(0, 1, 2)
        t = 2*np.pi*(np.arange(nt) + t0)/nt
        span = 2*np.pi/nfp*(1.0 if full else 0.5)
        p = span*(np.arange(npp) + p0)/npp
        T, P = np.meshgrid(t, p, indexing='ij')
        pts.append(mfb.flux_points(g, js, T, P).reshape(-1, 3))
    return np.concatenate(pts)


def scaled_points(bm, c_list, nt, npp, seed):
    rng = np.random.default_rng(seed)
    pts = []
    for c in c_list:
        t0, p0 = rng.uniform(0, 1, 2)
        t = 2*np.pi*(np.arange(nt) + t0)/nt
        p = 2*np.pi/bm['nfp']*(np.arange(npp) + p0)/npp
        T, P = np.meshgrid(t, p, indexing='ij')
        pts.append(mfb.surface(bm, T, P, scale=c)[0].reshape(-1, 3))
    return np.concatenate(pts)


def sources(bm, k, nt, npp):
    """Orbit representatives: cell-centred grid on Gamma scaled by k, first
    half period (the other half and the other periods are images)."""
    t = 2*np.pi*(np.arange(nt) + 0.5)/nt
    p = 2*np.pi/bm['nfp']*(np.arange(npp//2) + 0.5)/npp
    T, P = np.meshgrid(t, p, indexing='ij')
    return mfb.surface(bm, T, P, scale=k)[0].reshape(-1, 3)


def fit(bm, k, nts, nps, current, x, Bx, cond):
    y = sources(bm, k, nts, nps)
    A = mfb.monopole_matrix(y, bm['nfp'], x)
    rhs = (Bx - mfb.toroidal_term(x, current)).reshape(-1)
    col = np.linalg.norm(A, axis=0)
    q, *_ = scipy.linalg.lstsq(A/col, rhs, cond=cond, lapack_driver='gelsd')
    return mfb.ExternalField(current, y, q/col, bm['nfp'])


def rel(a, b):
    return np.linalg.norm(a - b, axis=-1).max()/np.linalg.norm(b, axis=-1).max()


def main():
    wout, out = sys.argv[1:3]
    k = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
    k2 = float(sys.argv[4]) if len(sys.argv) > 4 else 2.5
    ntq, npq = (int(v) for v in os.environ.get('MFB_QUAD', '1024 2048').split())
    nts, nps = (int(v) for v in os.environ.get('MFB_SRC', '64 48').split())
    os.makedirs(out, exist_ok=True)
    g = mfb.read_wout(wout)
    bm = mfb.boundary_modes(g)
    nfp = bm['nfp']

    xs, nds, B = quadrature(bm, ntq, npq)  # fit data and B.n check
    n = nds/np.linalg.norm(nds, axis=-1, keepdims=True)
    Bn = np.abs(np.sum(n*B, -1)).max()/np.linalg.norm(B, axis=-1).max()
    print(f'B.n check on Gamma ({ntq} x {nfp*npq} points): max |B.n|/max |B| = {Bn:.1e}')
    t = 2*np.pi*(np.arange(128) + 0.5)/128
    T, P = np.meshgrid(t, t/nfp, indexing='ij')
    Bq = mfb.boundary_field_nyquist(g, T, P)
    print(f'B on Gamma from R, Z, lambda against VMEC Nyquist B^theta, B^phi: '
          f'max |dB|/max |B| = {rel(mfb.boundary_field(bm, T, P), Bq):.1e}')
    np.savez(os.path.join(out, 'boundary.npz'), **bm)

    # linked current: circulation of B_ext along the magnetic axis, and VMEC's
    # covariant B_phi at the edge (2 pi bvco = mu0 I, loop on Gamma)
    p = 2*np.pi*np.arange(4*nfp*64)/(4*nfp*64)
    ra, za, rap, zap = mfb.axis(bm, p)
    xa = np.stack([ra*np.cos(p), ra*np.sin(p), za], -1)
    dxa = np.stack([rap*np.cos(p) - ra*np.sin(p), rap*np.sin(p) + ra*np.cos(p), zap], -1)
    Ba = mfb.virtual_casing(xs, nds, B, xa)
    current = np.sum(Ba*dxa)*(2*np.pi/len(p))/mfb.MU0
    bvco = (15*g['bvco'][-1] - 10*g['bvco'][-2] + 3*g['bvco'][-3])/8
    i_vmec = 2*np.pi*bvco/mfb.MU0
    print(f'linked current: circulation of B_ext on the axis {current:.9e} A, '
          f'2 pi bvco(s=1)/mu0 {i_vmec:.9e} A, rel. diff {abs(current/i_vmec - 1):.1e}')

    xf = surface_points(g, S_FIT, 40, 24, False, 1)
    xv = surface_points(g, S_VAL, 12, 12, True, 2)
    nB = len(xv)//len(S_VAL)
    cache = os.path.join(out, 'vc.npz')
    if os.path.exists(cache):
        d = np.load(cache)
        Bf, Bv = d['Bf'], d['Bv']
        print(open(os.path.join(out, 'vc_ladder.txt')).read(), end='')
    else:
        Bf = mfb.virtual_casing(xs, nds, B, xf)
        lines = ['virtual-casing quadrature ladder at validation points, max |dB|/max |B| '
                 'against the finest grid, per flux surface s:',
                 '  ntheta nphi/period  ' + '  '.join(f's={s:<6}' for s in S_VAL)]
        ladder = [(ntq//4, npq//4), (ntq//2, npq//2), (ntq, npq), (2*ntq, 2*npq)]
        Bl = [mfb.virtual_casing(*quadrature(bm, a, b), xv) for a, b in ladder]
        Bv = Bl[-1]
        for (a, b), Bq in zip(ladder[:-1], Bl[:-1]):
            lines.append(f'  {a:6d} {b:11d}  ' + '  '.join(
                f'{rel(Bq[i*nB:(i + 1)*nB], Bv[i*nB:(i + 1)*nB]):.1e}' for i in range(len(S_VAL))))
        lines.append(f'  fit data: s <= {S_FIT[-1]} with the {ntq} x {npq} grid')
        open(os.path.join(out, 'vc_ladder.txt'), 'w').write('\n'.join(lines) + '\n')
        print('\n'.join(lines))
        np.savez(cache, Bf=Bf, Bv=Bv)
    cond = float(os.environ.get('MFB_COND', '1e-12'))

    F1 = fit(bm, k, nts, nps, current, xf, Bf, cond)
    F2 = fit(bm, k2, nts + 8, nps + 8, current, xf, Bf, cond)
    mfb.save_field(os.path.join(out, 'fit.npz'), F1, scale=k)
    mfb.save_field(os.path.join(out, 'fit2.npz'), F2, scale=k2)
    print(f'fit: {len(xf)} points (half period), sources on Gamma scaled by {k} '
          f'({nts} x {nps} per period) and by {k2} ({nts + 8} x {nps + 8}), '
          f'SVD cutoff {cond:.0e}')
    print(f'  residual on fit points: {rel(F1(xf), Bf):.1e} / {rel(F2(xf), Bf):.1e}')
    for i, s in enumerate(S_VAL):
        sl = slice(i*nB, (i + 1)*nB)
        e1, e2 = F1(xv[sl]), F2(xv[sl])
        pw = (np.linalg.norm(e1 - Bv[sl], axis=-1)/np.linalg.norm(Bv[sl], axis=-1)).max()
        print(f'  validation s={s}: fit {rel(e1, Bv[sl]):.1e} (pointwise {pw:.1e}), '
              f'fit2 {rel(e2, Bv[sl]):.1e}')
    xo = scaled_points(bm, C_OUT, 33, 37, 3)
    no = len(xo)//len(C_OUT)
    for i, c in enumerate(C_OUT):
        sl = slice(i*no, (i + 1)*no)
        print(f'  Gamma scaled by {c}: fit against fit2 {rel(F1(xo[sl]), F2(xo[sl])):.1e}')


if __name__ == '__main__':
    main()
