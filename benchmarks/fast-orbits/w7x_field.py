"""Beam ions of W7-X to the edge of the plasma, guiding centres in both codes, in the field of one file, or to the wall (README.md).

Usage: w7x_field.py input WORK plasma|coils|wall OUT.h5 [TIME]   input of ASCOT5 for the births of WORK/births.csv
       w7x_field.py table WORK ENDS.csv[,...] OUT.h5[,...] [TIME]...    share of the ions lost up to each time [s]

table takes the mean over runs of the same births with other random numbers (control%seed in MILCA), which lowers the error of that code.

WORK holds wout_w7x.nc, births.csv and w7x.h5 of w7x.py. With plasma the field is that of wout_w7x.nc, which MILCA takes inside of the
plasma, with coils that of w7x.h5. With wall it is the first inside of the plasma and the second from the edge on, as in a run of MILCA
with wall_file, and the guiding centres go to the wall. With TIME the ions have no collisions and end there, without they go on until
they are thermal. MILCA takes orbits.nml, with wall the keys classical_diffusion and wall_gyration = .false. and else no wall_file, and
with TIME control%collisions = .false., control%t_max = TIME. Needs h5py, netCDF4, scipy.
"""
import multiprocessing
import sys
from pathlib import Path

import h5py
import numpy as np

PERIODS, BOX, NODES, ANGLES = 5, (4.2, 6.9, -1.35, 1.35), (181, 120, 181), 180
FINE, WIDTH = (361, 120, 361), 0.01  # grid of both fields together and share of the radius in which they pass into each other
U, QE, LOST = 1.66053906892e-27, 1.602176634e-19, 8 | 32  # bits of the ends on the wall and at the edge in ASCOT5


class File:
    """Shape and field of a wout file without Nyquist modes."""

    def __init__(self, path, nodes):
        from netCDF4 import Dataset
        self.nodes = nodes
        data = Dataset(path)
        self.m, self.n, self.r, self.z, self.lam, self.flux, self.iota = (
            np.array(data[k][:], float) for k in ("xm", "xn", "rmnc", "zmns", "lmns", "phi", "iotaf"))

    def surface(self, j, theta, phi):
        """R, Z, B_R, B_phi, B_Z and s on the surface j."""
        m, n, h = self.m, self.n, 1 / (len(self.r) - 1)
        c, s = np.cos(np.outer(theta, m) - n * phi), np.sin(np.outer(theta, m) - n * phi)
        r, z, lam = c @ self.r[j], s @ self.z[j], (self.lam[j] + self.lam[j + 1]) / 2
        r_u, z_u, r_v, z_v = -s @ (m * self.r[j]), c @ (m * self.z[j]), s @ (n * self.r[j]), -c @ (n * self.z[j])
        r_s, z_s = c @ (self.r[j + 1] - self.r[j - 1]) / 2 / h, s @ (self.z[j + 1] - self.z[j - 1]) / 2 / h
        jacobian = r * (r_u * z_s - r_s * z_u)
        flux = (self.flux[j + 1] - self.flux[j - 1]) / 2 / h / 2 / np.pi / jacobian
        u, v = flux * (self.iota[j] + c @ (n * lam)), flux * (1 + c @ (m * lam))
        return np.array([r, z, u * r_u + v * r_v, v * r, u * z_u + v * z_v, np.full(len(r), j * h)])

    def cut(self, phi):
        """B_R, B_phi, B_Z and s on the grid, going on straight in the root of s outside of the plasma, and the axis."""
        from scipy.interpolate import CloughTocher2DInterpolator, NearestNDInterpolator
        last, theta = len(self.r) - 1, np.arange(ANGLES) * 2 * np.pi / ANGLES
        chosen = np.unique(np.round(np.linspace(0.02, 1, 56)**2 * last).astype(int))
        chosen = chosen[(chosen >= 4) & (chosen <= last - 2)]
        shells, root = [self.surface(j, theta, phi) for j in chosen], np.sqrt(chosen / last)
        slope, edge = (shells[-1] - shells[-5]) / (root[-1] - root[-5]), shells[-1]
        for k in (0.02, 0.04, 0.06, 0.08, 0.12, 0.16):
            shells.append(edge + k * slope)
            shells[-1][5] = (root[-1] + k)**2
        axis = np.array([self.r[0] @ np.cos(self.n * phi), -self.z[0] @ np.sin(self.n * phi)])
        points = np.concatenate([np.concatenate([axis, shells[0][2:5].mean(1), [0]])[:, None], *shells], 1)
        x = np.meshgrid(np.linspace(*BOX[:2], self.nodes[0]), np.linspace(*BOX[2:], self.nodes[2]), indexing="ij")
        b = CloughTocher2DInterpolator(points[:2].T, points[2:].T)(*x)
        away = np.isnan(b[..., 0])
        b[away] = NearestNDInterpolator(points[:2].T, points[2:].T)(x[0][away], x[1][away])
        b[away, 3] = 1.6
        return b, axis


def refined(old, nodes):
    """Field of the coils [component, R, angle, Z] on the grid of the plasma."""
    from scipy.interpolate import RegularGridInterpolator
    nr, nphi, nz = old.shape[1:]
    known = np.linspace(*BOX[:2], nr), np.arange(-4, nphi + 5) / nphi, np.linspace(*BOX[2:], nz)
    at = np.meshgrid(np.linspace(*BOX[:2], nodes[0]), np.arange(nodes[1]) / nodes[1], np.linspace(*BOX[2:], nodes[2]), indexing="ij")
    return [RegularGridInterpolator(known, np.take(b, np.arange(-4, nphi + 5) % nphi, 1), method="cubic")(tuple(at)) for b in old]


def plasma_field(group, path, outside=False):
    """Puts the field of the wout file in place of that of the coils, with its sign, with outside only in the plasma. The field of the coils
    takes over within WIDTH of the radius, as sharply as MILCA changes at the edge."""
    nodes = FINE if outside else NODES
    with multiprocessing.Pool() as pool:
        cuts = pool.map(File(path, nodes).cut, np.arange(nodes[1]) * 2 * np.pi / PERIODS / nodes[1])
    b, axis = np.stack([c[0] for c in cuts], 1), np.array([c[1] for c in cuts])
    b[..., :3] *= np.sign(np.median(group["bphi"])) * np.sign(np.median(b[..., 1]))
    b[..., 3] = np.maximum(b[..., 3], 0)
    if outside:
        x = np.clip((np.sqrt(b[..., 3]) - 1) / WIDTH, 0, 1)
        share = x * x * (3 - 2 * x)
        for i, far in enumerate(refined(np.stack([group[k][:].transpose(2, 1, 0) for k in ("br", "bphi", "bz")]), nodes)):
            b[..., i] += share * (far - b[..., i])
    new = {k: b[..., i].transpose(2, 1, 0) for i, k in enumerate(("br", "bphi", "bz", "psi"))}
    new |= {p + k: np.array([n], "i4") for p in ("b_", "psi_") for k, n in zip(("nr", "nphi", "nz"), nodes)}
    new |= {"axis_nphi": np.array([nodes[1]], "i4"), "axisr": axis[:, 0], "axisz": axis[:, 1]}
    for k, v in new.items():
        del group[k]
        group[k] = v


def births(work):
    return np.genfromtxt(work / "births.csv", delimiter=",", skip_header=4)


def put_markers(group, b):
    phi = np.arctan2(b[:, 1], b[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    new = dict(r=np.hypot(b[:, 0], b[:, 1]), phi=np.rad2deg(phi), z=b[:, 2], vr=c * b[:, 3] + s * b[:, 4], vphi=c * b[:, 4] - s * b[:, 3],
               vz=b[:, 5], weight=b[:, 6], id=np.arange(1, len(b) + 1), n=np.array([len(b)]))
    for k in list(group):
        old = group[k][:]
        assert k in new or (old == old[0]).all(), k
        del group[k]
        group[k] = np.asarray(new.get(k, np.full(len(b), old[0])), old.dtype)


def prepare(work, field, out, time):
    with h5py.File(work / "w7x.h5") as old, h5py.File(out, "w") as new:
        new.attrs.update(old.attrs)
        for k in old:
            if k != "results":
                old.copy(k, new)
        bfield, marker, options = (new[k][list(new[k])[0]] for k in ("bfield", "marker", "options"))
        if field != "coils":
            plasma_field(bfield, work / "wout_w7x.nc", field == "wall")
        put_markers(marker, births(work))
        setting = dict(SIM_MODE=2, ENABLE_ADAPTIVE=0, FIXEDSTEP_USE_USERDEFINED=1, FIXEDSTEP_USERDEFINED=2e-8 if field == "wall" else 1e-7)
        if field != "wall":
            setting |= dict(ENDCOND_WALLHIT=0, ENDCOND_RHOLIM=1, ENDCOND_MAX_RHO=1, DISABLE_GCDIFF_CCOLL=1)
        if time:
            setting |= dict(ENABLE_COULOMB_COLLISIONS=0, ENDCOND_MAX_MILEAGE=time, ENABLE_ADAPTIVE=1, ADAPTIVE_TOL_ORBIT=1e-9, ADAPTIVE_MAX_DPHI=5,
                            ADAPTIVE_MAX_DRHO=1)
        for k, v in setting.items():
            options[k][...] = v


def milca_end(path):
    """Time of the loss, infinite without one, and the energy there."""
    end = np.genfromtxt(path, delimiter=",", names=True)
    return np.where(end["kind"] == 3, end["time_s"], np.inf), end["energy_J"]


def ascot5_end(path):
    with h5py.File(path) as file:
        end = file["results"][list(file["results"])[-1]]["endstate"]
        order = np.argsort(end["ids"][:].ravel())
        time, kind, momentum, mu, mass, *field = (end[k][:].ravel()[order] for k in ("mileage", "endcond", "ppar", "mu", "mass", "br", "bphi", "bz"))
    mass = mass * U if mass[0] > 1e-20 else mass
    return np.where(kind & LOST, time, np.inf), momentum**2 / 2 / mass + mu * QE * np.linalg.norm(field, axis=0)


def table(work, ends, out, times):
    """Ions and energy lost over those born, and the births that only one code loses in a pair of runs. The energy is that at the loss.
    Places of birth do not depend on random numbers, so that the error is that of the difference between the codes."""
    b = births(work)
    first, second = [milca_end(p) for p in ends.split(",")], [ascot5_end(p) for p in out.split(",")]
    ions = b[:, 6] / b[:, 6].sum()
    source = ions @ (b[:, 3:6]**2).sum(1) * 1.008 * U / 2
    print("time_s,weight,milca,ascot5,difference,error,only_milca,only_ascot5")
    for t in times:
        x, y = (np.mean([end <= t if np.isfinite(t) else np.isfinite(end) for end, _ in runs], 0) for runs in (first, second))
        for name in ("ions", "energy"):
            p, q = (ions * (v if name == "ions" else np.mean([np.where(np.isfinite(end) & (end <= t), e, 0) for end, e in runs], 0) / source)
                    for v, runs in ((x, first), (y, second)))
            d = p - q - ions * (p.sum() - q.sum())
            print(f"{t:.1e},{name},{p.sum():.5f},{q.sum():.5f},{p.sum() - q.sum():.5f},{np.sqrt(d @ d):.5f},{x @ (1 - y):.0f},{y @ (1 - x):.0f}")


if __name__ == "__main__":
    what, folder = sys.argv[1], Path(sys.argv[2])
    if what == "input":
        prepare(folder, sys.argv[3], sys.argv[4], float(sys.argv[5]) if len(sys.argv) > 5 else None)
    else:
        table(folder, sys.argv[3], sys.argv[4], [float(t) for t in sys.argv[5:]] or [np.inf])
