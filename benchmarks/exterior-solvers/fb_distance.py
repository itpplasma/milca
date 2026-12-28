#!/usr/bin/env python3
"""Distance of a computed plasma boundary from the exact one.

fb_distance.py TRUTH RESULT prints the largest and rms distance in mm of the
points of RESULT from the exact boundary, on 32 planes per field period times
256 points of RESULT (VMEC) or on MILCA's export grid.

TRUTH: surface.npz of free-boundary-reference/reference.py fit (xm, xn, rc,
zs), a traced surface_s1.00.txt (traced-vacuum-surface, planes that contain
those of RESULT) or reference.json of free-boundary-exact/solovev_exact.py, for which the
distance is (psi - psi_b)/|grad psi| (exact to second order in the distance).
RESULT: MILCA surface_s1.00.txt (columns phi theta R Z ...), a VMEC2000 wout
(.nc) or a VMEC++ output (.h5).
"""
import json
import sys

import numpy as np


def result_points(path, nfp):
    if path.endswith('.txt'):
        d = np.loadtxt(path)
        return d[:, 0], d[:, 2], d[:, 3]
    if path.endswith('.h5'):
        import h5py
        w = h5py.File(path)['wout']
        xm, xn, rmnc, zmns = (w[k][()] for k in ('xm', 'xn', 'rmnc', 'zmns'))
        rc, zs = (rmnc[:, -1], zmns[:, -1]) if rmnc.shape[0] == len(xm) else (rmnc[-1], zmns[-1])
    else:
        import netCDF4
        w = netCDF4.Dataset(path)
        if 'xm' not in w.variables:
            sys.exit(f'{path} holds no boundary: the run stopped before its output')
        xm, xn, rc, zs = w['xm'][:], w['xn'][:], w['rmnc'][-1], w['zmns'][-1]
    th, ph = np.meshgrid(2*np.pi*np.arange(256)/256, 2*np.pi*np.arange(32)/(32*nfp))
    a = np.multiply.outer(th.ravel(), xm) - np.multiply.outer(ph.ravel(), xn)
    return ph.ravel(), np.cos(a) @ rc, np.sin(a) @ zs


def curve_distance(curve, pts):
    """Distance of the points pts (complex R + iZ) from the closed polygon curve."""
    i = np.abs(pts[:, None] - curve[None, :]).argmin(1)
    best = np.full(len(pts), np.inf)
    for j in (i - 1, i):
        a, b = curve[j % len(curve)], curve[(j + 1) % len(curve)]
        u = np.clip(((pts - a)*np.conj(b - a)).real/np.abs(b - a)**2, 0, 1)
        best = np.minimum(best, np.abs(pts - a - u*(b - a)))
    return best


def main():
    truth, result = sys.argv[1:3]
    if truth.endswith('.json'):
        r = json.load(open(truth))
        _, R, Z = result_points(result, 1)
        a, b, pb, r0 = r['alpha'], r['beta'], r['psi_b'], r['raxis_cc']
        psi = a*(R*R - r0*r0)**2 + b*R*R*Z*Z
        g = np.hypot(4*a*R*(R*R - r0*r0) + 2*b*R*Z*Z, 2*b*R*R*Z)
        d = np.abs(psi - pb)/g
    else:
        if truth.endswith('.txt'):
            t = np.loadtxt(truth)
            planes = np.unique(t[:, 0])
            nfp = round(2*np.pi/(planes[1]*len(planes)))

            def exact(p):
                s = np.isclose(t[:, 0], p, rtol=0, atol=1e-9)
                return t[s, 2] + 1j*t[s, 3]
        else:
            z = np.load(truth)
            nfp = int(np.gcd.reduce(np.abs(z['xn'][z['xn'] != 0]).astype(int)))
            th = 2*np.pi*np.arange(8192)/8192

            def exact(p):
                a = np.multiply.outer(th, z['xm']) - p*z['xn']
                return np.cos(a) @ z['rc'] + 1j*(np.sin(a) @ z['zs'])
        ph, R, Z = result_points(result, nfp)
        d = np.empty(len(R))
        for p in np.unique(np.round(ph, 12)):
            s = np.isclose(ph, p)
            d[s] = curve_distance(exact(p), R[s] + 1j*Z[s])
    print(f'max {d.max()*1e3:.4f} mm rms {np.sqrt(np.mean(d**2))*1e3:.4f} mm')


if __name__ == '__main__':
    main()
