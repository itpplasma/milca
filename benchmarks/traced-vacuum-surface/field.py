"""Coil field of a VMEC mgrid file and of the matching coils file.

Mgrid: VMEC2000 (LIBSTELL mgrid_mod.f, read_mgrid_nc) sums
B = sum_g extcur(g) * (br_g, bp_g, bz_g) for any mgrid_mode; raw_coil_cur is
read but never applied. Arrays are (phi, zee, rad) in netCDF order, with
R_i = rmin + i dR, Z_j = zmin + j dZ, phi_k = 2 pi k / (nfp kp), k = 0..kp-1
(MAKEGRID task_mgrid.f: delp = fperiod/kp). Components are cylindrical
(R, phi, Z), right-handed, phi counter-clockwise seen from +Z.

Coils: MAKEGRID coils-dot format as read by LIBSTELL biotsavart.f: a filament
carries the current of its first node, its last node repeats the first, and a
single-node filament is a circular loop of radius x at height z about the Z
axis with normal +Z.
"""
import numpy as np
import netCDF4
from scipy import ndimage, special

MU0 = 4e-7 * np.pi


class Mgrid:
    def __init__(self, path, extcur, order=3, stride=1):
        with netCDF4.Dataset(path) as ds:
            self.nfp = int(ds['nfp'][...])
            ir, jz, kp = (int(ds[v][...]) for v in ('ir', 'jz', 'kp'))
            rmin, rmax = float(ds['rmin'][...]), float(ds['rmax'][...])
            zmin, zmax = float(ds['zmin'][...]), float(ds['zmax'][...])
            ncur = int(ds['nextcur'][...])
            if len(extcur) != ncur:
                raise ValueError('extcur length %d != nextcur %d' % (len(extcur), ncur))
            b = np.zeros((3, kp, jz, ir))
            a = np.zeros((3, kp, jz, ir))
            for g in range(ncur):
                for c, name in enumerate('rpz'):
                    b[c] += extcur[g] * np.asarray(ds['b%s_%03d' % (name, g + 1)][...])
                    a[c] += extcur[g] * np.asarray(ds['a%s_%03d' % (name, g + 1)][...])
        self.r = np.linspace(rmin, rmax, ir)
        self.z = np.linspace(zmin, zmax, jz)
        self.period = 2 * np.pi / self.nfp
        self.b_nodes = b
        self.a_nodes = a
        s = stride
        if (ir - 1) % s or (jz - 1) % s or kp % s:
            raise ValueError('stride does not divide the grid')
        self.r0, self.z0 = rmin, zmin
        self.dr, self.dz = s * (rmax - rmin) / (ir - 1), s * (zmax - zmin) / (jz - 1)
        self.kp = kp // s
        self.nr, self.nz = (ir - 1) // s + 1, (jz - 1) // s + 1
        self.dphi = self.period / self.kp
        self.order = order
        # one full period of wrapped copies on each side: the mirror boundary
        # of the prefilter then reaches the used period only as 0.27**kp
        self.coef_b = self._coef(b[:, ::s, ::s, ::s])
        self.coef_a = self._coef(a[:, ::s, ::s, ::s])

    def _coef(self, f):
        f = np.concatenate([f, f, f], axis=1)
        return np.stack([ndimage.spline_filter(fc, order=self.order, mode='mirror')
                         for fc in f])

    def _coords(self, R, phi, Z):
        R, phi, Z = np.broadcast_arrays(*(np.asarray(x, float) for x in (R, phi, Z)))
        i = (R - self.r0) / self.dr
        j = (Z - self.z0) / self.dz
        if (i.min() < 3 or j.min() < 3 or i.max() > self.nr - 4 or j.max() > self.nz - 4):
            raise ValueError('point within 3 cells of the mgrid edge')
        k = np.mod(phi, self.period) / self.dphi + self.kp
        return np.array([k.ravel(), j.ravel(), i.ravel()]), R.shape

    def _eval(self, coef, R, phi, Z):
        c, shape = self._coords(R, phi, Z)
        return np.array([ndimage.map_coordinates(cf, c, order=self.order, mode='mirror',
                                                 prefilter=False).reshape(shape)
                         for cf in coef])

    def B(self, R, phi, Z):
        """(B_R, B_phi, B_Z) in T."""
        return self._eval(self.coef_b, R, phi, Z)

    def A(self, R, phi, Z):
        """(A_R, A_phi, A_Z) in T m."""
        return self._eval(self.coef_a, R, phi, Z)


def read_coils(path):
    """Filaments as dicts: nodes (n,3), current, group. Single node = loop."""
    fils, nodes, cur = [], [], None
    with open(path) as f:
        lines = f.read().splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip().lower().startswith('begin filament'))
    for line in lines[start + 1:]:
        w = line.split()
        if not w or w[0].lower() in ('mirror', 'end'):
            continue
        x, y, z, c = (float(v) for v in w[:4])
        if not nodes:
            cur = c
        nodes.append((x, y, z))
        if len(w) >= 5:
            fils.append({'nodes': np.array(nodes), 'current': cur, 'group': int(w[4])})
            nodes = []
    return fils


def _segments_B(P, A, Bn, I):
    """Straight segments A->B with currents I at points P (n,3)."""
    out = np.zeros_like(P)
    for s in range(0, len(A), 64):
        Ri = P[:, None, :] - A[None, s:s + 64]
        Rf = P[:, None, :] - Bn[None, s:s + 64]
        ri = np.linalg.norm(Ri, axis=2)
        rf = np.linalg.norm(Rf, axis=2)
        fac = I[None, s:s + 64] * (ri + rf) / (ri * rf * (ri * rf + np.sum(Ri * Rf, axis=2)))
        out += np.einsum('ns,nsc->nc', fac, np.cross(Ri, Rf))
    return MU0 / (4 * np.pi) * out


def loop_B(P, radius, z0, current):
    """Circular loop about the Z axis, normal +Z, elliptic integrals."""
    x, y, z = P[:, 0], P[:, 1], P[:, 2] - z0
    rho = np.hypot(x, y)
    a = radius
    q = (a + rho) ** 2 + z ** 2
    m = 4 * a * rho / q
    K, E = special.ellipk(m), special.ellipe(m)
    d = (a - rho) ** 2 + z ** 2
    c = MU0 * current / (2 * np.pi * np.sqrt(q))
    bz = c * (K + (a * a - rho ** 2 - z ** 2) / d * E)
    brho = c * z / rho * (-K + (a * a + rho ** 2 + z ** 2) / d * E)
    return np.stack([brho * x / rho, brho * y / rho, bz], axis=1)


class Coils:
    def __init__(self, path, scale=None, groups=None):
        """scale: dict group -> multiplier of the file currents (extcur)."""
        self.fils = [f for f in read_coils(path) if groups is None or f['group'] in groups]
        scale = scale or {}
        segA, segB, segI, self.loops = [], [], [], []
        for f in self.fils:
            I = f['current'] * scale.get(f['group'], 1.0)
            n = f['nodes']
            if len(n) == 1:
                self.loops.append((n[0, 0], n[0, 2], I))
                continue
            if len(n) == 2:
                raise ValueError('two-node filament not supported')
            ring = n[:-1]
            segA.append(ring)
            segB.append(np.roll(ring, -1, axis=0))
            segI.append(np.full(len(ring), I))
        self.A = np.concatenate(segA) if segA else np.zeros((0, 3))
        self.Bn = np.concatenate(segB) if segB else np.zeros((0, 3))
        self.I = np.concatenate(segI) if segI else np.zeros(0)

    def B_xyz(self, P):
        P = np.atleast_2d(P)
        out = _segments_B(P, self.A, self.Bn, self.I) if len(self.I) else np.zeros_like(P)
        for a, z0, I in self.loops:
            out += loop_B(P, a, z0, I)
        return out

    def B(self, R, phi, Z):
        R, phi, Z = np.broadcast_arrays(*(np.asarray(x, float) for x in (R, phi, Z)))
        c, s = np.cos(phi.ravel()), np.sin(phi.ravel())
        P = np.stack([R.ravel() * c, R.ravel() * s, Z.ravel()], axis=1)
        b = self.B_xyz(P)
        br = b[:, 0] * c + b[:, 1] * s
        bp = -b[:, 0] * s + b[:, 1] * c
        return np.array([br, bp, b[:, 2]]).reshape((3,) + R.shape)
