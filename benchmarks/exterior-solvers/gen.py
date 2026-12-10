#!/usr/bin/env python3
"""Surfaces, interior filaments and off-surface targets of the exterior benchmark.

gen.py QA_INPUT HSX_WOUT OUTDIR [CASE ...]

QA_INPUT: input.LandremanPaul2021_QA, HSX_WOUT: wout_QHS_mn1824_ns101.nc
(both listed in benchmarks/configurations/manifest.json, '-' when neither
qa nor hsx is asked for). Writes for each surface S in CASE (default tor,
ell, qa, hsx):

  S.surf      lines m n rc zs, R = sum rc cos(m theta - n nfp phi),
              Z = sum zs sin(...), phi the cylindrical angle
  S-F.fil     filament set F (polygons, all periods): lines x y z I, I the
              current (A) of the segment to the next point, I = 0 closes a
              polygon (MAKEGRID convention)
  S.tgt       off-surface targets: lines x y z d/a, x = X + d n, one period
  meta.json   nfp, minor radius a, and per set the net toroidal current,
              the smallest filament-surface distance over a and B_ref, the
              largest |B| of the set on S (128 x 64 points per period)

Filament sets (none is related to the construction of any method):
  loops-far   three tilted circular loops per half period, radius 0.1 a,
              current +-100 kA, at random (theta, phi) and tilt, moved along
              the ray from A (below) to the surface until the filament is
              0.25 a from S (positions that cannot reach 0.25 a are drawn
              again); stellarator images (x, -y, -z) carry the opposite
              current, so the field has the symmetry of a VMEC field
  loops-near  the same at 0.08 a
  helix       one closed helix R = R_A + 0.4 r_A cos(nfp phi), Z = Z_A +
              0.4 r_A sin(nfp phi), A the midpoint of the theta = 0 and
              theta = pi points, r_A(phi) the distance from A to the nearest
              point of S in the plane; 100 kA along +phi (net toroidal
              current). A circle of the plane, not a scaled copy of S, so it
              does not lie on a source surface of the point-source method
"""
import json
import re
import sys

import numpy as np

MMAX, NMAX = 8, 6
NLOOP, NPOLY = 3, 96


def vmec_input_modes(path):
    modes = {}
    text = open(path).read()
    for key, n, m, val in re.findall(
            r'\b(RBC|ZBS)\(\s*(-?\d+)\s*,\s*(-?\d+)\s*\)\s*=\s*([-+0-9.eEdD]+)', text):
        n, m = int(n), int(m)
        if m > MMAX or abs(n) > NMAX:
            continue
        r, z = modes.get((m, n), (0.0, 0.0))
        v = float(val.replace('D', 'e').replace('d', 'e'))
        modes[(m, n)] = (v, z) if key == 'RBC' else (r, v)
    return modes


def wout_modes(path):
    import netCDF4
    w = netCDF4.Dataset(path)
    nfp = int(w['nfp'][:])
    xm, xn = w['xm'][:], w['xn'][:]
    rc, zs = w['rmnc'][-1], w['zmns'][-1]
    modes = {}
    for m, n, r, z in zip(xm, xn, rc, zs):
        m, n = int(m), int(round(n/nfp))
        if m <= MMAX and abs(n) <= NMAX:
            modes[(m, n)] = (float(r), float(z))
    return modes, nfp


class Surface:
    def __init__(self, modes, nfp):
        self.nfp = nfp
        k = sorted(modes)
        self.m = np.array([q[0] for q in k], float)
        self.n = np.array([q[1] for q in k], float)
        self.rc = np.array([modes[q][0] for q in k])
        self.zs = np.array([modes[q][1] for q in k])
        self.a = np.sqrt(np.sum(np.where(self.m == 1, self.rc**2 + self.zs**2, 0))/2)
        # outward normal: x + 0.01 a n lies outside S
        self.orientation = 1.0
        x, nrm = self.point_normal(np.zeros(1), np.zeros(1))
        if self.inside(x + 0.01*self.a*nrm)[0]:
            self.orientation = -1.0

    def rz(self, th, ph):
        a = np.multiply.outer(th, self.m) - np.multiply.outer(ph, self.n*self.nfp)
        return np.cos(a) @ self.rc, np.sin(a) @ self.zs

    def point_normal(self, th, ph):
        a = np.multiply.outer(th, self.m) - np.multiply.outer(ph, self.n*self.nfp)
        c, s = np.cos(a), np.sin(a)
        r, z = c @ self.rc, s @ self.zs
        rt, zt = -s @ (self.m*self.rc), c @ (self.m*self.zs)
        rp, zp = s @ (self.n*self.nfp*self.rc), -c @ (self.n*self.nfp*self.zs)
        cp, sp = np.cos(ph), np.sin(ph)
        x = np.stack([r*cp, r*sp, z], -1)
        xt = np.stack([rt*cp, rt*sp, zt], -1)
        xp = np.stack([rp*cp - r*sp, rp*sp + r*cp, zp], -1)
        nrm = self.orientation*np.cross(xt, xp)
        return x, nrm/np.linalg.norm(nrm, axis=-1, keepdims=True)

    def axis(self, ph):
        r0, z0 = self.rz(np.zeros_like(ph), ph)
        r1, z1 = self.rz(np.full_like(ph, np.pi), ph)
        return 0.5*(r0 + r1), 0.5*(z0 + z1)

    def cloud(self, nt=400, npp=200):
        th, ph = np.meshgrid(2*np.pi*np.arange(nt)/nt,
                             2*np.pi*np.arange(npp*self.nfp)/(npp*self.nfp), indexing='ij')
        return self.point_normal(th.ravel(), ph.ravel())[0]

    def inside(self, x):
        rr, ph, zz = np.hypot(x[:, 0], x[:, 1]), np.arctan2(x[:, 1], x[:, 0]), x[:, 2]
        th = 2*np.pi*np.arange(720)/720
        ok = []
        for r, p, z in zip(rr, ph, zz):
            pr, pz = self.rz(th, np.full_like(th, p))
            crossing = ((pz > z) != (np.roll(pz, -1) > z)) & \
                (r < pr + (z - pz)*(np.roll(pr, -1) - pr)/(np.roll(pz, -1) - pz + 1e-300))
            ok.append(crossing.sum() % 2 == 1)
        return np.array(ok)


def distance(x, cloud):
    from scipy.spatial import cKDTree
    return cKDTree(cloud).query(x)[0]


def biot_savart(pts, cur, x):
    """Exact field (T) of the polygons pts(N, 3) with segment currents cur(N)."""
    b = np.zeros_like(x)
    mu = 1e-7
    for i in np.nonzero(cur)[0]:
        ra, rb = pts[i] - x, pts[i + 1] - x
        la, lb = np.linalg.norm(ra, axis=1), np.linalg.norm(rb, axis=1)
        f = mu*cur[i]*(la + lb)/(la*lb*(la*lb + np.sum(ra*rb, axis=1)))
        b += f[:, None]*np.cross(ra, rb)
    return b


def periods(polys, nfp):
    """All nfp rotations of the polygons (list of (points, current))."""
    out = []
    for p in range(nfp):
        c, s = np.cos(2*np.pi*p/nfp), np.sin(2*np.pi*p/nfp)
        rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        out += [(q @ rot.T, i) for q, i in polys]
    return out


def ring(centre, normal, radius):
    e1 = np.cross(normal, [0.0, 0.0, 1.0] if abs(normal[2]) < 0.9 else [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    t = 2*np.pi*np.arange(NPOLY + 1)/NPOLY
    return centre + radius*(np.outer(np.cos(t), e1) + np.outer(np.sin(t), e2))


def loops(surf, cloud, target, seed):
    rng = np.random.default_rng(seed)
    polys = []
    while len(polys) < 2*NLOOP:
        th, ph = rng.uniform(0, 2*np.pi), rng.uniform(0.1, 0.9)*np.pi/surf.nfp
        nrm = rng.normal(size=3)
        nrm /= np.linalg.norm(nrm)
        cur = rng.choice([-1.0, 1.0])*1e5
        ar, az = surf.axis(np.array([ph]))
        a = np.array([ar[0]*np.cos(ph), ar[0]*np.sin(ph), az[0]])
        x = surf.point_normal(np.array([th]), np.array([ph]))[0][0]
        lo, hi = 0.0, 1.0
        for _ in range(50):
            rho = 0.5*(lo + hi)
            q = ring(a + rho*(x - a), nrm, 0.1*surf.a)
            d = distance(q, cloud).min()
            if surf.inside(q[::8]).all() and d > target*surf.a:
                lo = rho
            else:
                hi = rho
        q = ring(a + lo*(x - a), nrm, 0.1*surf.a)
        if not surf.inside(q).all() or distance(q, cloud).min() < 0.98*target*surf.a:
            continue
        polys += [(q, cur), (q*[1, -1, -1], -cur)]
    return periods(polys, surf.nfp)


def helix(surf):
    n = 256*surf.nfp
    ph = 2*np.pi*np.arange(n + 1)/n
    ar, az = surf.axis(ph)
    th = 2*np.pi*np.arange(360)/360
    rad = np.array([np.hypot(*(np.array(surf.rz(th, np.full_like(th, p))) - [[r0], [z0]])).min()
                    for p, r0, z0 in zip(ph, ar, az)])
    r = ar + 0.4*rad*np.cos(surf.nfp*ph)
    z = az + 0.4*rad*np.sin(surf.nfp*ph)
    q = np.stack([r*np.cos(ph), r*np.sin(ph), z], -1)
    if not surf.inside(q[::4]).all():
        raise RuntimeError('helix outside the surface')
    return [(q, 1e5)]


RING_D = (1.0, 0.5, 0.25, 0.12, 0.06)


def coaxial_ring(surf, d):
    n = 256*surf.nfp
    ph = 2*np.pi*np.arange(n + 1)/n
    r = surf.rc[(surf.m == 0) & (surf.n == 0)][0] + (1 - d)*surf.a
    return [(np.stack([r*np.cos(ph), r*np.sin(ph), 0*ph], -1), 1e5)]


def write_polys(path, polys):
    pts, cur = [], []
    with open(path, 'w') as f:
        for q, i in polys:
            for k, p in enumerate(q):
                c = 0.0 if k == len(q) - 1 else i
                f.write(f'{p[0]:.17e} {p[1]:.17e} {p[2]:.17e} {c:.17e}\n')
                pts.append(p)
                cur.append(c)
    return np.array(pts), np.array(cur)


def main():
    qa_in, hsx_wout, out = sys.argv[1:4]
    names = sys.argv[4:] or ['tor', 'ell', 'qa', 'hsx']
    build = {'tor': lambda: (Surface({(0, 0): (1.0, 0.0), (1, 0): (0.3, 0.3)}, 5), 0),
             'ell': lambda: (Surface({(0, 0): (1.0, 0.0), (1, 0): (0.3, 0.3), (1, 1): (0.05, -0.05)}, 5), 1),
             'qa': lambda: (Surface(vmec_input_modes(qa_in), 2), 2),
             'hsx': lambda: (Surface(*wout_modes(hsx_wout)), 3)}
    meta = {}
    for name in names:
        surf, seed = build[name]()
        with open(f'{out}/{name}.surf', 'w') as f:
            for m, n, r, z in zip(surf.m, surf.n, surf.rc, surf.zs):
                f.write(f'{int(m)} {int(n)} {r:.17e} {z:.17e}\n')
        cloud = surf.cloud()
        th, ph = np.meshgrid(2*np.pi*np.arange(128)/128, 2*np.pi*np.arange(64)/(64*surf.nfp),
                             indexing='ij')
        xs = surf.point_normal(th.ravel(), ph.ravel())[0]
        if name == 'tor':
            sets = {f'ring-{d:.2f}': (coaxial_ring(surf, d), 1e5) for d in RING_D}
        else:
            sets = {'loops-far': (loops(surf, cloud, 0.25, seed), 0.0),
                    'loops-near': (loops(surf, cloud, 0.08, seed), 0.0),
                    'helix': (helix(surf), 1e5)}
        meta[name] = {'nfp': surf.nfp, 'a': surf.a, 'R0': float(surf.rc[(surf.m == 0) & (surf.n == 0)][0])}
        for fname, (polys, inet) in sets.items():
            pts, cur = write_polys(f'{out}/{name}-{fname}.fil', polys)
            meta[name][fname] = {'net_current': inet,
                                 'dmin_over_a': float(distance(pts, cloud).min()/surf.a),
                                 'bref': float(np.linalg.norm(biot_savart(pts, cur, xs), axis=1).max()),
                                 'segments': int(np.count_nonzero(cur))}
        th, ph = np.meshgrid(2*np.pi*np.arange(32)/32, 2*np.pi*np.arange(8)/(8*surf.nfp),
                             indexing='ij')
        x, nrm = surf.point_normal(th.ravel(), ph.ravel())
        with open(f'{out}/{name}.tgt', 'w') as f:
            for dfrac in (0.05, 0.25):
                y = x + dfrac*surf.a*nrm
                keep = (distance(y, cloud) > 0.9*dfrac*surf.a) & ~surf.inside(y)
                for p in y[keep]:
                    f.write(f'{p[0]:.17e} {p[1]:.17e} {p[2]:.17e} {dfrac}\n')
        tg = np.loadtxt(f'{out}/{name}.tgt')
        meta[name]['targets'] = {'0.05': int(np.sum(tg[:, 3] < 0.1)), '0.25': int(np.sum(tg[:, 3] > 0.1))}
    json.dump(meta, open(f'{out}/meta.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
