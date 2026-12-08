"""Step 5: distance between closed surface cross-sections, plane by plane.

usage: surfdist.py A.txt B.txt     files with columns phi angle R Z [...]
       surfdist.py --test          analytic ellipse tests
Each plane of B is a closed curve through its points in file order, as a
periodic cubic spline in chord length. Distances are from every point of A
to that curve (and back), minimised by Newton on the spline parameter.
"""
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree


def closed_spline(P):
    seg = np.linalg.norm(np.diff(np.vstack([P, P[:1]]), axis=0), axis=1)
    s = np.r_[0, np.cumsum(seg)]
    return CubicSpline(s, np.vstack([P, P[:1]]), bc_type='periodic'), s[-1]


def point_curve_distance(Q, P):
    """Distance of points Q (n,2) from the closed curve through P (m,2);
    signed version is positive outside the curve."""
    sp, L = closed_spline(P)
    t = np.linspace(0, L, 32 * len(P), endpoint=False)
    _, k = cKDTree(sp(t)).query(Q)
    s = t[k]
    for _ in range(10):
        r = sp(s) - Q
        c1, c2 = sp(s, 1), sp(s, 2)
        s = np.mod(s - np.sum(r * c1, 1) / (np.sum(c1 * c1, 1) + np.sum(r * c2, 1)), L)
    r = Q - sp(s)
    c1 = sp(s, 1)
    area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    side = np.sign(area) * np.sign(r[:, 0] * c1[:, 1] - r[:, 1] * c1[:, 0])
    d = np.linalg.norm(r, axis=1)
    return d, side * d


def read_planes(path):
    x = np.loadtxt(path)
    planes = {}
    for phi in np.unique(x[:, 0]):
        planes[phi] = x[x[:, 0] == phi][:, 2:4]
    return planes


def compare(a, b):
    A, B = read_planes(a), read_planes(b)
    rows = []
    for pa in A:
        pb = min(B, key=lambda p: abs(p - pa))
        if abs(pb - pa) > 1e-9:
            continue
        dab = point_curve_distance(A[pa], B[pb])[1]
        dba = point_curve_distance(B[pb], A[pa])[1]
        rows.append((pa, np.abs(dab).max(), np.sqrt(np.mean(dab ** 2)), dab.mean(),
                     np.abs(dba).max(), np.sqrt(np.mean(dba ** 2))))
    print('# phi  max|d(A->B)|  rms d(A->B)  mean signed d(A->B, + = A outside B)  '
          'max|d(B->A)|  rms d(B->A)   [m]')
    for r in rows:
        print('%.6f  %.3e  %.3e  %+.3e  %.3e  %.3e' % r)
    r = np.array(rows)
    print('# planes %d: max %.3e m, rms %.3e m (A->B); max %.3e m (B->A)'
          % (len(rows), r[:, 1].max(), np.sqrt(np.mean(r[:, 2] ** 2)), r[:, 4].max()))
    return r


def ellipse(t, a, b, x0=0.78, z0=0.0):
    return np.stack([x0 + a * np.cos(t), z0 + b * np.sin(t)], 1)


def test():
    a, b, d = 0.2, 0.12, 1e-4
    rng = np.random.default_rng(0)
    t = rng.uniform(0, 2 * np.pi, 2000)
    tang = np.stack([-a * np.sin(t), b * np.cos(t)], 1)
    n = np.stack([tang[:, 1], -tang[:, 0]], 1) / np.linalg.norm(tang, axis=1)[:, None]
    ok = True
    for m in (128, 1024):
        P = ellipse(2 * np.pi * np.arange(m) / m, a, b)
        for sgn in (1, -1):
            dist, signed = point_curve_distance(ellipse(t, a, b) + sgn * d * n, P)
            e = np.abs(signed - sgn * d).max()
            print('parallel curve at %+.0e m of an ellipse (%d points): max |d - exact| %.2e m'
                  % (sgn * d, m, e))
            ok &= e < 1e-6 if m == 128 else e < 1e-9
        # ellipse with both semi-axes larger by d: distance d at the four vertices, less between
        Q = ellipse(np.linspace(0, 2 * np.pi, 4000, endpoint=False), a + d, b + d)
        dist, signed = point_curve_distance(Q, P)
        print('ellipse (a+d, b+d) vs ellipse (a, b) (%d points): max d %.9e m (exact %.0e), '
              'min signed %.3e' % (m, dist.max(), d, signed.min()))
        ok &= abs(dist.max() - d) < (1e-6 if m == 128 else 1e-9) and signed.min() > 0
    print('PASS' if ok else 'FAIL')
    return ok


if __name__ == '__main__':
    if sys.argv[1] == '--test':
        sys.exit(0 if test() else 1)
    compare(sys.argv[1], sys.argv[2])
