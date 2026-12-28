#!/usr/bin/env python3
"""External field that holds a given fixed-boundary equilibrium.

virtual_casing.py BOUNDARY_FIELD NFP OUT [options]

BOUNDARY_FIELD is out/boundary_field.txt of a converged MILCA fixed-boundary
run. Inside the boundary the field of the currents outside is

    B_ext(x) = -1/(4 pi) oint [(n x B) x r + (n . B) r]/|r|^3 dA,  r = x - y.

It is evaluated at depth --fit (in minor radii) and fitted by point sources at
distance --distance outside the boundary and a wire on the z axis. Writes

  OUT/sources.txt  input of external_sources: n c, then x y z q
  OUT/surface.npz  the exact boundary (layout of reference.py fit)

and prints the error of the fit at half the depth, where it was not fitted,
and its difference from B on the boundary, which is the error of a vacuum
equilibrium and the plasma field otherwise. Needs numpy.
"""
import argparse
import os

import numpy as np


def series(f, nt, npp):
    """Fourier interpolation of f(phi, theta, k) on nt x npp points."""
    c = np.fft.fft2(f, axes=(0, 1))/(f.shape[0]*f.shape[1])
    kp, kt = (np.fft.fftfreq(n, 1/n).astype(int) for n in f.shape[:2])
    g = np.zeros((npp, nt, f.shape[2]), complex)
    # without the Nyquist modes; modes above a coarse grid alias, exact at its points
    a, b = np.abs(kp) < f.shape[0]//2, np.abs(kt) < f.shape[1]//2
    np.add.at(g, np.ix_(kp[a] % npp, kt[b] % nt), c[np.ix_(a, b)])
    return np.fft.ifft2(g, axes=(0, 1)).real*npp*nt


def geometry(f, nfp):
    """Points, outward normal times dA/(dtheta dphi) and B on one period."""
    phi = 2*np.pi*np.arange(len(f))[:, None]/(nfp*len(f))
    c, s = np.cos(phi), np.sin(phi)
    R, Z, Rt, Rp, Zt, Zp, BR, Bp, BZ = np.moveaxis(f, 2, 0)

    def xyz(r, p, z):
        return np.stack([r*c - p*s, r*s + p*c, z], -1)
    x = xyz(R, 0, Z)
    a = np.cross(xyz(Rt, 0, Zt), xyz(Rp, R, Zp))
    return x, a*np.sign(np.sum(x*a)), xyz(BR, Bp, BZ)


def rotate(v, k, nfp):
    c, s = np.cos(2*np.pi*k/nfp), np.sin(2*np.pi*k/nfp)
    return v @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def external_field(points, f, nfp):
    """B_ext at points inside the boundary f."""
    y, a, b = (v.reshape(-1, 3) for v in geometry(f, nfp))
    a = a*(2*np.pi)**2/(nfp*len(y))
    sheet, charge = np.cross(a, b), np.sum(a*b, 1)
    out = np.empty_like(points)
    for i, p in enumerate(points):
        total = 0
        for k in range(nfp):
            r = rotate(p, -k, nfp) - y
            w = np.sum(r*r, 1)**-1.5
            # sum of sheet x r w and charge r w
            m = sheet.T @ (r*w[:, None])
            v = np.array([m[1, 2] - m[2, 1], m[2, 0] - m[0, 2], m[0, 1] - m[1, 0]])
            total = total + rotate(v + (charge*w) @ r, k, nfp)
        out[i] = -total/(4*np.pi)
    return out


def images(y, nfp):
    """All periods and stellarator images of y with the sign of the strength."""
    return [(rotate(y*m, k, nfp), s) for k in range(nfp) for m, s in ((np.ones(3), 1), (np.array([1, -1, -1]), -1))]


def design(x, y, nfp):
    """Field at x of unit sources y with their images and of the unit wire."""
    a = np.zeros((len(x), 3, len(y) + 1))
    for yi, s in images(y, nfp):
        r = x[:, None] - yi[None]
        a[:, :, :-1] += s*(r/np.sum(r*r, 2)[..., None]**1.5).transpose(0, 2, 1)
    rr = x[:, 0]**2 + x[:, 1]**2
    a[:, 0, -1], a[:, 1, -1] = -x[:, 1]/rr, x[:, 0]/rr
    return a.reshape(3*len(x), -1)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('boundary_field'); p.add_argument('nfp', type=int); p.add_argument('out')
    p.add_argument('--fit', type=float, default=0.1)
    p.add_argument('--distance', type=float, default=0.5)
    p.add_argument('--sources', type=int, nargs=2, default=[48, 48], metavar=('THETA', 'PHI'),
                   help='source grid on half a period')
    p.add_argument('--quadrature', type=int, nargs=2, default=[512, 1024], metavar=('THETA', 'PHI'),
                   help='virtual-casing grid on one period')
    p.add_argument('--modes', type=int, nargs=2, default=[24, 16], metavar=('M', 'N'))
    a = p.parse_args()
    nfp = a.nfp
    d = np.loadtxt(a.boundary_field)
    nt = len(np.unique(d[:, 0]))
    f = d[:, 2:].reshape(-1, nt, 9)
    npp = len(f)
    fine = series(f, *a.quadrature)
    section = 0.5*np.abs(np.mean(np.sum(f[..., 0]*f[..., 4], 1) - np.sum(f[..., 1]*f[..., 2], 1)))
    minor = np.sqrt(section*2*np.pi/nt/np.pi)

    def shell(depth, mt, mp, shift=0):
        """mt x mp points of half a period at depth inside the boundary, the
        planes shifted by half a step for shift = 1."""
        x, n, b = (rotate(v[:mp], shift/(4*mp), nfp) for v in
                   geometry(series(f, mt, 4*mp)[shift::2], nfp))
        n /= np.linalg.norm(n, axis=2, keepdims=True)
        return (x - depth*minor*n).reshape(-1, 3), b.reshape(-1, 3)

    # source planes between the symmetry planes, so that no image coincides
    y, _ = shell(-a.distance, *a.sources, shift=1)
    x, _ = shell(a.fit, 64, 32)
    A = design(x, y, nfp)
    scale = np.linalg.norm(A, axis=0)
    q = np.linalg.lstsq(A/scale, external_field(x, fine, nfp).ravel(), rcond=1e-14)[0]/scale

    def error(points, b):
        return np.abs(design(points, y, nfp) @ q - b.ravel()).max()/np.linalg.norm(b, axis=1).max()
    x, _ = shell(a.fit/2, 32, 8, shift=1)
    print(f'minor radius {minor:.4f} m, {len(y)*2*nfp} sources')
    print(f'fit against virtual casing at depth {a.fit/2:g} a: {error(x, external_field(x, fine, nfp)):.2e}')
    print(f'fit against B on the boundary: {error(*shell(0, 64, 32)):.2e}')

    os.makedirs(a.out, exist_ok=True)
    rows = [np.c_[yi, s*q[:-1]] for yi, s in images(y, nfp)]
    np.savetxt(os.path.join(a.out, 'sources.txt'), np.concatenate(rows), fmt='%.17e',
               header=f'{len(y)*2*nfp} {q[-1]:.17e}', comments='')
    m, n = (v.ravel() for v in np.meshgrid(np.arange(a.modes[0] + 1), np.arange(-a.modes[1], a.modes[1] + 1), indexing='ij'))
    keep = (m > 0) | (n >= 0)
    m, n = m[keep], n[keep]
    c = np.fft.fft2(f[..., :2], axes=(0, 1))/(npp*nt)
    weight = np.where((m == 0) & (n == 0), 1, 2)
    np.savez(os.path.join(a.out, 'surface.npz'), xm=m, xn=n*nfp,
             rc=weight*c[-n, m, 0].real, zs=-weight*c[-n, m, 1].imag)


if __name__ == '__main__':
    main()
