"""Field of a VMEC file in space for the orbits of MILCA, and its Boozer angles."""
import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import CloughTocher2DInterpolator, CubicSpline, NearestNDInterpolator


class Vmec:
    """Stellarator-symmetric equilibrium, lengths and field multiplied by scale_l and scale_b."""

    def __init__(self, wout, scale_b=1, scale_l=1):
        d = Dataset(wout)
        d.set_auto_mask(False)
        self.nfp, ns = int(d["nfp"][()]), int(d["ns"][()])
        self.xm, self.xn = np.asarray(d["xm"][:]), np.asarray(d["xn"][:])
        # files of MILCA hold the geometry and lambda alone, from which the field follows
        self.harmonics = "xm_nyq" in d.variables
        self.xmq, self.xnq = (np.asarray(d[k][:]) if self.harmonics else None for k in ("xm_nyq", "xn_nyq"))
        full = np.sqrt(np.linspace(0, 1, ns))
        half = np.sqrt((np.arange(1, ns) - 0.5) / (ns - 1))
        self.rmnc, self.zmns = (CubicSpline(full, d[k][:] * scale_l) for k in ("rmnc", "zmns"))
        unit = {"bsupumnc": scale_b / scale_l, "bsupvmnc": scale_b / scale_l, "bmnc": scale_b,
                "bsubumnc": scale_b * scale_l, "bsubvmnc": scale_b * scale_l, "gmnc": scale_l**3, "lmns": 1}
        self.half = {k: CubicSpline(half, d[k][1:] * f) for k, f in unit.items() if k in d.variables}
        self.iota = CubicSpline(half, d["iotas"][1:])
        self.sign = float(d["signgs"][()])
        self.psi_edge = float(d["phi"][-1]) * scale_b * scale_l**2 / (2 * np.pi)  # Wb/rad

    def plane(self, rho, u, phi):
        """R, Z, (B_R, B_phi, B_Z) on rho x u at the toroidal angle phi, rho^2 = s."""
        xm, xn = self.xm, self.xn
        a = np.outer(xm, u) - (xn * phi)[:, None]
        c, s = np.cos(a), np.sin(a)
        rm, zm = self.rmnc(rho), self.zmns(rho)
        r, z = rm @ c, zm @ s
        if self.harmonics:
            q = np.outer(self.xmq, u) - (self.xnq * phi)[:, None]
            sup_u, sup_v = self.half["bsupumnc"](rho) @ np.cos(q), self.half["bsupvmnc"](rho) @ np.cos(q)
        else:
            lam, jacobian = self.half["lmns"](rho), self.jacobian(rho, a)
            sup_v = self.sign * self.psi_edge * (1 + (lam * xm) @ c) / jacobian
            sup_u = self.sign * self.psi_edge * (self.iota(rho)[:, None] + (lam * xn) @ c) / jacobian
        b_r = sup_u * (-(rm * xm) @ s) + sup_v * ((rm * xn) @ s)
        b_z = sup_u * ((zm * xm) @ c) + sup_v * (-(zm * xn) @ c)
        return r, z, np.stack([b_r, r * sup_v, b_z])

    def jacobian(self, rho, a):
        """R (R_u Z_s - R_s Z_u) on rho x points with the phases a(mode, point)."""
        c, s, rm, zm = np.cos(a), np.sin(a), self.rmnc(rho), self.zmns(rho)
        r_s, z_s = (f(rho, 1) @ g / (2 * rho[:, None]) for f, g in ((self.rmnc, c), (self.zmns, s)))
        return (rm @ c) * (-(rm * self.xm) @ s * z_s - r_s * ((zm * self.xm) @ c))

    def cosine(self, name, s, u, v):
        """Sum of the cosine coefficients of a field at (s, u, v), arrays u and v of one shape."""
        a = np.multiply.outer(np.asarray(u), self.xmq) - np.multiply.outer(np.asarray(v), self.xnq)
        return np.cos(a) @ self.half[name](np.sqrt(s))

    def strength(self, s, u, v):
        return self.cosine("bmnc", s, u, v)

    def write_field(self, path, nodes, label=False):
        """nfp, nodes, box, B(3, R, phi, Z) and, with label, s(R, phi, Z)."""
        nr, nphi, nz = nodes
        u = 2 * np.pi * np.arange(160) / 160
        rho = np.linspace(0.012, 1.15, 110)
        planes = [self.plane(rho, u, 2 * np.pi / self.nfp * j / nphi) for j in range(nphi)]
        inside = rho <= 1.1
        box = [
            min(p[0][inside].min() for p in planes), max(p[0][inside].max() for p in planes),
            min(p[1][inside].min() for p in planes), max(p[1][inside].max() for p in planes)]
        gr, gz = np.linspace(*box[:2], nr), np.linspace(*box[2:], nz)
        node = np.array(np.meshgrid(gr, gz, indexing="ij")).reshape(2, -1).T
        out = np.empty((nz, nphi, nr, 4))
        for j, (r, z, b) in enumerate(planes):
            point = np.c_[r.ravel(), z.ravel()]
            value = np.c_[b.reshape(3, -1).T, np.repeat(rho**2, len(u))]
            f = CloughTocher2DInterpolator(point, value)(node)
            hole = np.isnan(f[:, 0])
            f[hole] = NearestNDInterpolator(point, value)(node[hole])
            out[:, j] = f.reshape(nr, nz, 4).transpose(1, 0, 2)
        with open(path, "wb") as file:
            np.array([self.nfp, nr, nphi, nz], "i4").tofile(file)
            np.array(box).tofile(file)
            out[..., :3].tofile(file)
            if label:
                out[..., 3].tofile(file)

    def write_wall(self, path, nu=128, nv=384):
        """Triangles of the last closed surface."""
        phi = 2 * np.pi * np.arange(nv) / nv
        edge = np.empty((nv, nu, 3))
        for k, p in enumerate(phi):
            r, z, _ = self.plane(np.array([1.0]), 2 * np.pi * np.arange(nu) / nu, p)
            edge[k] = np.c_[r[0] * np.cos(p), r[0] * np.sin(p), z[0]]
        a, b, c, e = edge, np.roll(edge, -1, 0), np.roll(edge, (-1, -1), (0, 1)), np.roll(edge, -1, 1)
        wall = np.concatenate([np.stack([a, b, c], 2).reshape(-1, 3, 3), np.stack([a, c, e], 2).reshape(-1, 3, 3)])
        with open(path, "wb") as file:
            np.array([len(wall)], "i4").tofile(file)
            wall.tofile(file)

    def surface_points(self, s, nu=64, nv=64):
        """Points of one period and the volume per s and angles next to them."""
        u, v = (x.ravel() for x in np.meshgrid(2 * np.pi * np.arange(nu) / nu,
                                               2 * np.pi / self.nfp * np.arange(nv) / nv))
        a = np.multiply.outer(u, self.xm) - np.multiply.outer(v, self.xn)
        r, z = np.cos(a) @ self.rmnc(np.sqrt(s)), np.sin(a) @ self.zmns(np.sqrt(s))
        weight = abs(self.jacobian(np.array([np.sqrt(s)]), a.T)[0])
        return np.c_[r * np.cos(v), r * np.sin(v), z], weight

    def boozer(self, s, nt, nz):
        """|B|(theta, zeta) on nt x nz uniform Boozer angles of one period, iota, G, I.

        B = G grad zeta + I grad theta + beta grad s with zeta = v + nu, theta = u + lambda + iota nu,
        nu = (w - I lambda)/(G + iota I) and w the periodic part of the scalar potential.
        """
        rho, iota = np.sqrt(s), float(self.iota(np.sqrt(s)))
        bu, bv = self.half["bsubumnc"](rho), self.half["bsubvmnc"](rho)
        zero = (self.xmq == 0) & (self.xnq == 0)
        cur, g = float(bu[zero][0]), float(bv[zero][0])
        m, n = np.where(self.xmq == 0, 1, self.xmq), np.where(self.xnq == 0, 1, self.xnq)
        w = np.where(self.xmq != 0, bu / m, np.where(zero, 0, -bv / n))
        lam = self.half["lmns"](rho)

        def angles(u, v):
            q = np.multiply.outer(u, self.xmq) - np.multiply.outer(v, self.xnq)
            a = np.multiply.outer(u, self.xm) - np.multiply.outer(v, self.xn)
            shift = np.sin(a) @ lam
            nu = (np.sin(q) @ w - cur * shift) / (g + iota * cur)
            return shift + iota * nu, nu

        theta, zeta = np.meshgrid(2 * np.pi * np.arange(nt) / nt, 2 * np.pi / self.nfp * np.arange(nz) / nz,
                                  indexing="ij")
        u, v = theta.copy(), zeta.copy()
        for _ in range(200):
            du, dv = angles(u, v)
            change = np.abs(np.r_[(theta - du - u).ravel(), (zeta - dv - v).ravel()]).max()
            u, v = theta - du, zeta - dv
            if change < 1e-12:
                break
        else:
            raise RuntimeError("Boozer angles")
        return self.strength(s, u, v), iota, g, cur
