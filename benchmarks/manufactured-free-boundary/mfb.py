"""Shared routines of the manufactured free-boundary benchmark.

Conventions: VMEC angles theta, phi (geometric toroidal angle), R = sum rc
cos(m theta - n phi), Z = sum zs sin(m theta - n phi), n includes nfp.
Cartesian x = (R cos phi, R sin phi, Z). SI units.
"""
import os
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

MU0 = 4e-7*np.pi
NTHREADS = int(os.environ.get('MFB_THREADS', '8'))


# ---------------------------------------------------------------- VMEC++ output

def read_wout(path):
    w = h5py.File(path, 'r')['wout']
    g = {k: w[k][()] for k in ('nfp', 'ns', 'xm', 'xn', 'xm_nyq', 'xn_nyq',
                               'rmnc', 'zmns', 'bsupumnc', 'bsupvmnc',
                               'lmns', 'raxis_cc', 'zaxis_cs', 'bvco', 'phipf',
                               'iotaf', 'signgs', 'volume', 'wb', 'ier_flag',
                               'fsqr', 'fsqz', 'fsql')}
    for k in ('rmnc', 'zmns', 'lmns', 'bsupumnc', 'bsupvmnc'):   # (modes, ns)
        if g[k].shape[0] == g['ns'] and g[k].shape[1] != g['ns']:
            g[k] = g[k].T
    return g


def edge_extrapolate(f):
    """Value at s = 1 of a half-mesh quantity f[:, 1:] (quadratic, O(h^3))."""
    return (15*f[:, -1] - 10*f[:, -2] + 3*f[:, -3])/8


def boundary_modes(g):
    """Fourier data of Gamma, of its radial derivative and of lambda at s = 1.

    R_s, Z_s: one-sided third-order differences of the full-mesh R, Z;
    lambda: quadratic extrapolation of the half mesh.  Only the main VMEC
    spectrum (m < mpol, |n| <= ntor nfp) enters, not the Nyquist spectrum.
    """
    h = 1.0/(g['ns'] - 1)

    def ds(f):
        return (11*f[:, -1] - 18*f[:, -2] + 9*f[:, -3] - 2*f[:, -4])/(6*h)
    return dict(nfp=int(g['nfp']), xm=g['xm'].astype(float),
                xn=g['xn'].astype(float), rc=g['rmnc'][:, -1],
                zs=g['zmns'][:, -1], rc_s=ds(g['rmnc']), zs_s=ds(g['zmns']),
                lam=edge_extrapolate(g['lmns']), iota=g['iotaf'][-1],
                phip=g['signgs']*g['phipf'][-1]/(2*np.pi),
                raxis=g['raxis_cc'], zaxis=g['zaxis_cs'])


# ---------------------------------------------------------- Fourier evaluation

def _trig(m, n, theta, phi):
    a = np.multiply.outer(theta, m) - np.multiply.outer(phi, n)
    return np.cos(a), np.sin(a)


class Series:
    """Sums of coef cos(m theta - n phi) and coef sin(...), pointwise for
    equal-shape theta, phi or, with grid=True, on the tensor grid of 1-D
    theta x phi (separable, cost O((N_theta + N_phi) K + N_theta N_phi K))."""

    def __init__(self, m, n, theta, phi, grid=False):
        self.grid = grid
        if grid:
            at, ap = np.multiply.outer(theta, m), np.multiply.outer(phi, n)
            self.ct, self.st, self.cp, self.sp = np.cos(at), np.sin(at), np.cos(ap), np.sin(ap)
        else:
            self.c_, self.s_ = _trig(m, n, theta, phi)

    def cos(self, coef):
        if self.grid:
            return (self.ct*coef) @ self.cp.T + (self.st*coef) @ self.sp.T
        return self.c_ @ coef

    def sin(self, coef):
        if self.grid:
            return (self.st*coef) @ self.cp.T - (self.ct*coef) @ self.sp.T
        return self.s_ @ coef


def _angles(theta, phi, grid):
    return np.meshgrid(theta, phi, indexing='ij') if grid else (theta, phi)


def surface(bm, theta, phi, scale=1.0, grid=False):
    """Points and tangents of Gamma (scale 1) or of Gamma scaled about the
    magnetic axis in each phi plane.  theta, phi: equal-shape arrays, or 1-D
    with grid=True (result on the tensor grid).
    Returns x (...,3), x_theta, x_phi."""
    f = Series(bm['xm'], bm['xn'], theta, phi, grid)
    m, n = bm['xm'], bm['xn']
    R, Z = f.cos(bm['rc']), f.sin(bm['zs'])
    Rt, Zt = f.sin(-m*bm['rc']), f.cos(m*bm['zs'])
    Rp, Zp = f.sin(n*bm['rc']), f.cos(-n*bm['zs'])
    theta, phi = _angles(theta, phi, grid)
    if scale != 1.0:
        ra, za, rap, zap = axis(bm, phi)
        R, Z = ra + scale*(R - ra), za + scale*(Z - za)
        Rt, Zt = scale*Rt, scale*Zt
        Rp, Zp = rap + scale*(Rp - rap), zap + scale*(Zp - zap)
    cp, sp = np.cos(phi), np.sin(phi)
    x = np.stack([R*cp, R*sp, Z], -1)
    xt = np.stack([Rt*cp, Rt*sp, Zt], -1)
    xp = np.stack([Rp*cp - R*sp, Rp*sp + R*cp, Zp], -1)
    return x, xt, xp


def flux_points(g, js, theta, phi):
    """Points on the full-mesh flux surface js of a VMEC++ output."""
    a = np.multiply.outer(theta, g['xm']) - np.multiply.outer(phi, g['xn'])
    R, Z = np.cos(a) @ g['rmnc'][:, js], np.sin(a) @ g['zmns'][:, js]
    return np.stack([R*np.cos(phi), R*np.sin(phi), Z], -1)


def axis(bm, phi):
    k = np.arange(len(bm['raxis']))*bm['nfp']
    a = np.multiply.outer(phi, k)
    ra, za = np.cos(a) @ bm['raxis'], -np.sin(a) @ bm['zaxis']
    rap, zap = -(np.sin(a)*k) @ bm['raxis'], -(np.cos(a)*k) @ bm['zaxis']
    return ra, za, rap, zap


def boundary_field(bm, theta, phi, grid=False):
    """Cartesian B = B^theta x_theta + B^phi x_phi on Gamma with
    sqrt(g) B^theta = Phi'(iota - lambda_phi), sqrt(g) B^phi = Phi'(1 + lambda_theta),
    sqrt(g) = R (R_theta Z_s - R_s Z_theta), Phi' = (dPhi/ds)/(2 pi)."""
    f = Series(bm['xm'], bm['xn'], theta, phi, grid)
    m, n = bm['xm'], bm['xn']
    R = f.cos(bm['rc'])
    Rt, Zt = f.sin(-m*bm['rc']), f.cos(m*bm['zs'])
    Rs, Zs = f.cos(bm['rc_s']), f.sin(bm['zs_s'])
    lt, lp = f.cos(m*bm['lam']), f.cos(-n*bm['lam'])
    sqrtg = R*(Rt*Zs - Rs*Zt)
    bu = bm['phip']*(bm['iota'] - lp)/sqrtg
    bv = bm['phip']*(1 + lt)/sqrtg
    _, xt, xp = surface(bm, theta, phi, grid=grid)
    return bu[..., None]*xt + bv[..., None]*xp


def boundary_field_nyquist(g, theta, phi):
    """Same field from VMEC's Nyquist spectra of B^theta, B^phi (half mesh,
    extrapolated); an independent route used as a check."""
    bm = boundary_modes(g)
    c, _ = _trig(g['xm_nyq'].astype(float), g['xn_nyq'].astype(float), theta, phi)
    bu, bv = c @ edge_extrapolate(g['bsupumnc']), c @ edge_extrapolate(g['bsupvmnc'])
    _, xt, xp = surface(bm, theta, phi)
    return bu[..., None]*xt + bv[..., None]*xp


def torus_grid(nfp, ntheta, nphi_period, offset=0.5, grid=False):
    """Uniform (theta, phi) grid on the full torus, cell-centred by default;
    1-D axes with grid=True, else the 2-D mesh."""
    t = 2*np.pi*(np.arange(ntheta) + offset)/ntheta
    p = 2*np.pi*(np.arange(nfp*nphi_period) + offset)/(nfp*nphi_period)
    return (t, p) if grid else np.meshgrid(t, p, indexing='ij')


def outward_area(x, xt, xp, ntheta, nphi_total):
    """Outward vector area elements n dS on a full-torus grid."""
    N = np.cross(xt, xp)*(2*np.pi/ntheta)*(2*np.pi/nphi_total)
    R = np.hypot(x[..., 0], x[..., 1])
    phi = np.arctan2(x[..., 1], x[..., 0])
    # vector from the cross-section centroid of each phi column
    rc = R.mean(0, keepdims=True)
    zc = x[..., 2].mean(0, keepdims=True)
    d = np.stack([(R - rc)*np.cos(phi), (R - rc)*np.sin(phi), x[..., 2] - zc], -1)
    if np.sum(N*d) < 0:
        N = -N
    return N


# ------------------------------------------------------------ kernel sums

def _parallel(targets, fn, chunk=32):
    out = np.empty_like(targets)
    chunk = max(1, min(chunk, len(targets)))
    idx = [slice(i, min(i + chunk, len(targets))) for i in range(0, len(targets), chunk)]

    def work(sl):
        out[sl] = fn(targets[sl])
    with ThreadPoolExecutor(NTHREADS) as ex:
        list(ex.map(work, idx))
    return out


def virtual_casing(xs, nds, B, xt, normal=False):
    """-(1/4 pi) sum [(n dS x B) x r + (n dS . B) r]/|r|^3, r = xt - xs.

    xs, nds, B: surface points, outward vector area elements and field on a
    closed surface; xt: targets.  For B . n = 0 the second term vanishes and
    is left out unless normal=True.  Returns B_ext at targets inside the
    surface (see README for the derivation and the two tests).
    """
    xs, nds, B = (a.reshape(-1, 3) for a in (xs, nds, B))
    a = np.cross(nds, B)
    ax = np.cross(a, xs)
    b = np.sum(nds*B, -1)
    bx = b[:, None]*xs
    s2 = np.sum(xs*xs, -1)

    def fn(t):
        r2 = np.sum(t*t, -1)[:, None] + s2[None] - 2*t @ xs.T
        w = np.maximum(r2, 0)**-1.5
        # sum_j w_ij a_j x (t_i - xs_j) = (W a)_i x t_i - (W (a x xs))_i
        out = np.cross(w @ a, t) - w @ ax
        if normal:
            out += (w @ b)[:, None]*t - w @ bx
        return -out/(4*np.pi)
    return _parallel(np.ascontiguousarray(xt.reshape(-1, 3)), fn,
                     int(2e7)//len(xs)).reshape(xt.shape)


def biot_savart_polygon(nodes, current, xt):
    """Exact field of a closed polygon current (nodes (N,3), last != first)."""
    a = nodes
    b = np.roll(nodes, -1, 0)

    def fn(t):
        ra = t[:, None, :] - a[None]
        rb = t[:, None, :] - b[None]
        la, lb = np.linalg.norm(ra, axis=-1), np.linalg.norm(rb, axis=-1)
        f = (la + lb)/(la*lb*(la*lb + np.sum(ra*rb, -1)))
        return MU0*current/(4*np.pi)*np.einsum('ij,ijk->ik', f, np.cross(ra, rb))
    return _parallel(np.ascontiguousarray(xt.reshape(-1, 3)), fn).reshape(xt.shape)


def circle(center, normal, radius, n=2000):
    normal = np.asarray(normal, float)/np.linalg.norm(normal)
    u = np.cross(normal, [0.3, 0.5, 0.8])
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    t = 2*np.pi*np.arange(n)/n
    return np.asarray(center) + radius*(np.outer(np.cos(t), u) + np.outer(np.sin(t), v))


# ------------------------------------------- external field representation

def stell_images(y, nfp):
    """Images of points y (K,3) under the nfp rotations and stellarator
    symmetry (x, y, z) -> (x, -y, -z).  Returns points (2 nfp K, 3), signs."""
    pts, sgn = [], []
    for k in range(nfp):
        a = 2*np.pi*k/nfp
        Rm = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        p = y @ Rm.T
        pts += [p, p*[1, -1, -1]]
        sgn += [np.ones(len(y)), -np.ones(len(y))]
    return np.concatenate(pts), np.concatenate(sgn)


def toroidal_term(x, current):
    """mu0 I/(2 pi R) e_phi in Cartesian components."""
    R2 = x[..., 0]**2 + x[..., 1]**2
    c = MU0*current/(2*np.pi)
    return np.stack([-c*x[..., 1]/R2, c*x[..., 0]/R2, np.zeros_like(R2)], -1)


def monopole_matrix(y, nfp, xt):
    """Columns: field at xt (M,3) of the symmetric orbit of a unit monopole at
    each y (K,3).  Shape (3 M, K), rows ordered point-major."""
    pts, sgn = stell_images(y, nfp)
    K = len(y)
    xt = xt.reshape(-1, 3)
    A = np.zeros((len(xt), 3, K))
    for j in range(2*nfp):
        p, s = pts[j*K:(j + 1)*K], sgn[j*K]
        r = xt[:, None, :] - p[None]
        A += s*np.transpose(r*np.sum(r*r, -1)[..., None]**-1.5, (0, 2, 1))
    return A.reshape(-1, K)


class ExternalField:
    """B = mu0 I/(2 pi R) e_phi + sum_k q_k (x - y_k)/|x - y_k|^3 over all
    symmetric images of the monopoles y_k."""

    def __init__(self, current, y, q, nfp):
        self.current, self.nfp = current, nfp
        self.pts, sgn = stell_images(y, nfp)
        self.q = sgn*np.tile(q, 2*nfp)

    def __call__(self, xt):
        shape = xt.shape
        pts, q = self.pts, self.q

        def fn(t):
            r = t[:, None, :] - pts[None]
            w = q[None]*np.sum(r*r, -1)**-1.5
            return np.einsum('ij,ijk->ik', w, r)
        xt = np.ascontiguousarray(xt.reshape(-1, 3))
        return (_parallel(xt, fn, chunk=256) + toroidal_term(xt, self.current)).reshape(shape)


def save_field(path, f, **extra):
    np.savez(path, current=f.current, nfp=f.nfp, pts=f.pts, q=f.q, **extra)


def load_field(path):
    d = np.load(path)
    f = ExternalField.__new__(ExternalField)
    f.current, f.nfp, f.pts, f.q = float(d['current']), int(d['nfp']), d['pts'], d['q']
    return f


# ------------------------------------------------------------ geometry tools

def plane_curve(bm, phi, n=4096):
    t = 2*np.pi*np.arange(n)/n
    x, _, _ = surface(bm, t, np.full(n, phi))
    return np.hypot(x[:, 0], x[:, 1]), x[:, 2]


def point_curve_distance(bm, phi, R, Z, n=4096, newton=8):
    """Distance in the plane phi from points (R, Z) to the curve of Gamma:
    nearest of n samples, refined by Newton on theta."""
    Rc, Zc = plane_curve(bm, phi, n)
    i = np.argmin((R[:, None] - Rc[None])**2 + (Z[:, None] - Zc[None])**2, 1)
    t = 2*np.pi*i/n
    m, k = bm['xm'], bm['xn']
    for _ in range(newton):
        a = np.multiply.outer(t, m) - k*phi
        c, s = np.cos(a), np.sin(a)
        r, z = c @ bm['rc'], s @ bm['zs']
        rt, zt = -(s*m) @ bm['rc'], (c*m) @ bm['zs']
        rtt, ztt = -(c*m*m) @ bm['rc'], -(s*m*m) @ bm['zs']
        g = (r - R)*rt + (z - Z)*zt
        h = rt*rt + zt*zt + (r - R)*rtt + (z - Z)*ztt
        t = t - g/h
    a = np.multiply.outer(t, m) - k*phi
    return np.hypot(np.cos(a) @ bm['rc'] - R, np.sin(a) @ bm['zs'] - Z)


def inside_polygon(R, Z, Rc, Zc):
    """Even-odd rule for points (R, Z) against the closed polygon (Rc, Zc)."""
    inside = np.zeros(R.shape, bool)
    Rn, Zn = np.roll(Rc, -1), np.roll(Zc, -1)
    for r0, z0, r1, z1 in zip(Rc, Zc, Rn, Zn):
        cross = (z0 > Z) != (z1 > Z)
        rx = r0 + (Z - z0)*(r1 - r0)/np.where(z1 == z0, 1, z1 - z0)
        inside ^= cross & (R < rx)
    return inside
