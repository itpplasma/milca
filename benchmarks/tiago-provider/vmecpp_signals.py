"""Signals of the reconstruction case from VMEC++ and virtual casing, against those of MILCA.

vmecpp_signals.py solve NS [PARAMETER STEP]   writes signals_NS_PARAMETER_STEP.txt
vmecpp_signals.py compare NS MILCA            MILCA: file written by `test_tiago_reconstruction FILE`

Needs numpy, netCDF4 and vmecpp. The case is that of test_tiago_reconstruction.f90 without shift.
"""

import sys

import numpy as np

MU0 = 4e-7 * np.pi
UNIT = np.array([5.6e5, 4.5e5, 1.1e6, -0.55e6, 0.015, 3.0])
TRUTH = np.array([1.05, 0.93, 1.04, 0.95, 1.10, 0.98])
STEPS = ["0.01", "0.01", "0.02", "0.02", "0.05", "0.02"]
WIRE = 3.0  # T m
MPOL, NTOR, NFP = 6, 2, 2


def segments():
    """Start and end points of the coil segments and the group of each."""
    a = 2 * np.pi * np.arange(24) / 24
    coils = [np.stack([8 * np.cos(a), 8 * np.sin(a), 0 * a + z], 1) for z in (4.0, -4.0)]
    window = np.array([[5, -1.5, 0], [7, -1.5, 0], [7, 1.5, 0], [5, 1.5, 0.0]])
    coils += [window, window * [-1, -1, 1]]
    group = np.concatenate([np.full(len(c), k // 2) for k, c in enumerate(coils)])
    return np.concatenate(coils), np.concatenate([np.roll(c, -1, 0) for c in coils]), group


START, END, GROUP = segments()


def coil_field(points, current):
    """Magnetic field of the segments."""
    b = np.zeros_like(points)
    for u, v, i in zip(START, END, current):
        r1, r2 = points - u, points - v
        n1, n2 = np.linalg.norm(r1, axis=-1), np.linalg.norm(r2, axis=-1)
        scale = (n1 + n2) / (n1 * n2 * (n1 * n2 + (r1 * r2).sum(-1)))
        b += 1e-7 * i * np.cross(r1, r2) * scale[..., None]
    return b


def coil_potential(points, current):
    """Vector potential of the segments."""
    a = np.zeros_like(points)
    for u, v, i in zip(START, END, current):
        length = np.linalg.norm(v - u)
        n = np.linalg.norm(points - u, axis=1) + np.linalg.norm(points - v, axis=1)
        a += 1e-7 * i * ((v - u) / length) * np.log((n + length) / (n - length))[:, None]
    return a


def write_mgrid(name, nphi):
    from netCDF4 import Dataset

    r, z = np.linspace(1.2, 4.8, 101), np.linspace(-1.8, 1.8, 101)
    phi = 2 * np.pi / NFP * np.arange(nphi) / nphi
    pp, zz, rr = np.meshgrid(phi, z, r, indexing="ij")
    points = np.stack([rr * np.cos(pp), rr * np.sin(pp), zz], -1)
    with Dataset(name, "w", format="NETCDF3_64BIT_OFFSET") as f:
        sizes = dict(stringsize=30, external_coil_groups=3, dim_00001=1, external_coils=3,
                     rad=r.size, zee=z.size, phi=nphi)
        for key, value in sizes.items():
            f.createDimension(key, value)
        for key, value in dict(ir=r.size, jz=z.size, kp=nphi, nfp=NFP, nextcur=3).items():
            f.createVariable(key, "i4")[...] = value
        for key, value in dict(rmin=r[0], zmin=z[0], rmax=r[-1], zmax=z[-1]).items():
            f.createVariable(key, "f8")[...] = value
        f.createVariable("mgrid_mode", "S1", ("dim_00001",))[:] = b"S"
        names = f.createVariable("coil_group", "S1", ("external_coil_groups", "stringsize"))
        for k, label in enumerate(("loops", "window", "wire")):
            names[k] = np.array(list(label.ljust(30)), "S1")
        f.createVariable("raw_coil_cur", "f8", ("external_coils",))[:] = 1
        for k in range(3):
            if k < 2:
                b = coil_field(points, (GROUP == k) * 1.0)
                br = b[..., 0] * np.cos(pp) + b[..., 1] * np.sin(pp)
                bp = b[..., 1] * np.cos(pp) - b[..., 0] * np.sin(pp)
                bz = b[..., 2]
            else:
                br, bp, bz = 0 * rr, 1 / rr, 0 * rr
            for label, value in (("br", br), ("bp", bp), ("bz", bz)):
                f.createVariable(f"{label}_{k + 1:03d}", "f8", ("phi", "zee", "rad"))[:] = value


def solve(x, ns):
    """Free-boundary equilibrium. The current runs against VMEC's toroidal angle.

    One radial grid: with a sequence of grids VMEC++ 0.9.5 stops here with "failed during the
    first iterations".
    """
    import vmecpp

    nphi = 32
    write_mgrid("mgrid.nc", nphi)
    boundary = np.zeros((MPOL, 2 * NTOR + 1))
    boundary[1, NTOR] = 1
    major = boundary.copy()
    major[0, NTOR] = 3
    i = vmecpp.VmecInput(rbc=major, zbs=boundary, mpol=MPOL, ntor=NTOR)
    i.lasym, i.nfp, i.ntheta, i.nzeta = False, NFP, 2 * MPOL + 10, nphi
    i.ns_array, i.ftol_array = np.array([ns]), np.array([1e-14])
    i.niter_array = np.array([60000])
    i.phiedge, i.delt, i.nvacskip = float(x[5]), 0.5, 3
    i.ncurr, i.pcurr_type, i.ac = 1, "power_series", np.array([x[2], 2 * x[3]])
    i.curtor = -float(x[2] + x[3])
    i.pmass_type, i.am = "power_series", np.array([1, -2, 1.0]) * x[4] / MU0
    i.gamma, i.pres_scale = 0, 1
    i.lfreeb, i.mgrid_file, i.extcur = True, "mgrid.nc", np.array([x[0], x[1], WIRE])
    i.raxis_c, i.zaxis_s = np.r_[3.0, np.zeros(NTOR)], np.zeros(NTOR + 1)
    return vmecpp.run(i, max_threads=2, verbose=False).wout


def edge_sheet(w, nt=128, nz=256):
    """Points of the plasma edge and n x B times the area element."""
    t, f = np.meshgrid(2 * np.pi * np.arange(nt) / nt, 2 * np.pi * np.arange(nz) / nz,
                       indexing="ij")

    def table(q, modes):
        q = np.asarray(q)
        return q if q.shape[0] == modes else q.T

    def cosine(c, m, n):
        return np.cos(t[..., None] * m - f[..., None] * n) @ c

    def sine(c, m, n):
        return np.sin(t[..., None] * m - f[..., None] * n) @ c

    m, n = w.xm, w.xn
    rc, zs = table(w.rmnc, len(m))[:, -1], table(w.zmns, len(m))[:, -1]
    r, z = cosine(rc, m, n), sine(zs, m, n)
    c, s = np.cos(f), np.sin(f)
    rt, rf = -sine(m * rc, m, n), sine(n * rc, m, n)
    points = np.stack([r * c, r * s, z], -1)
    et = np.stack([rt * c, rt * s, cosine(m * zs, m, n)], -1)
    ef = np.stack([rf * c - r * s, rf * s + r * c, -cosine(n * zs, m, n)], -1)

    def edge(q):
        q = table(q, len(w.xm_nyq))
        return cosine(1.5 * q[:, -1] - 0.5 * q[:, -2], w.xm_nyq, w.xn_nyq)

    b = edge(w.bsupumnc)[..., None] * et + edge(w.bsupvmnc)[..., None] * ef
    normal = np.cross(et, ef)
    outward = points - np.stack([3 * c, 3 * s, 0 * c], -1)
    normal *= np.sign((normal * outward).sum(-1).mean())
    weight = (2 * np.pi / nt) * (2 * np.pi / nz)
    return points.reshape(-1, 3), np.cross(normal, b).reshape(-1, 3) * weight


def signals(x, w):
    """Probes, toroidal flux loops and Rogowski coil of the test."""
    source, sheet = edge_sheet(w)
    current = np.where(GROUP == 0, x[0], x[1])

    def plasma_field(points):
        out = []
        for p in points:
            d = p - source
            out.append(np.cross(sheet, d).T @ (np.linalg.norm(d, axis=1) ** -3) / (4 * np.pi))
        return np.array(out)

    def plasma_potential(points):
        return np.array([sheet.T @ (1 / np.linalg.norm(p - source, axis=1)) for p in points]) \
            / (4 * np.pi)

    major, minor, probes, turns, loops = 3.1, 1.6, 12, 120, 6
    a = 2 * np.pi * (np.arange(turns) + 0.5) / turns
    ring = np.stack([major + minor * np.cos(a), 0 * a, minor * np.sin(a)], 1)
    along = 2 * np.pi * minor / turns * np.stack([-np.sin(a), 0 * a, np.cos(a)], 1)
    enclosed = (plasma_field(ring) * along).sum() / (MU0 * (x[2] + x[3]))
    print(f"plasma current from the field outside over its value {enclosed:.7f}")
    out = []
    for phi in (0.0, np.pi / 2):
        b = 2 * np.pi * (np.arange(1, probes + 1) - 0.5) / probes
        toroidal = np.array([np.cos(phi), np.sin(phi)])
        points = np.column_stack([(major + minor * np.cos(b))[:, None] * toroidal,
                                  minor * np.sin(b)])
        even = np.arange(1, probes + 1) % 2 == 0
        radial = np.where(even, -np.sin(b), np.cos(b))
        vertical = np.where(even, np.cos(b), np.sin(b))
        axis = np.column_stack([radial[:, None] * toroidal, vertical])
        out += list(((plasma_field(points) + coil_field(points, current)) * axis).sum(1))
    for j in range(loops):
        b = 2 * np.pi * (j + 0.5) / loops
        r = major + minor * np.cos(b)
        points = np.stack([r * np.cos(a), r * np.sin(a), 0 * a + minor * np.sin(b)], 1)
        step = 2 * np.pi * r / turns * np.stack([-np.sin(a), np.cos(a), 0 * a], 1)
        potential = plasma_potential(points) + coil_potential(points, current)
        out.append((potential * step).sum())
    out.append(((plasma_field(ring) + coil_field(ring, current)) * along).sum())
    return np.array(out)


def compare(ns, name):
    milca = np.loadtxt(name)
    value = np.loadtxt(f"signals_{ns}_0_0.txt")
    sigma = 3e-3 * np.concatenate([np.full(24, abs(milca[:24, 0]).max()),
                                   np.full(6, abs(milca[24:30, 0]).max()),
                                   [abs(milca[30, 0])]])
    d = (value - milca[:, 0]) / sigma
    print(f"signals: difference over the noise, rms {np.sqrt(np.mean(d**2)):.3f}, "
          f"largest {abs(d).max():.3f}")
    for k, h in enumerate(STEPS, 1):
        up, down = (np.loadtxt(f"signals_{ns}_{k}_{s}{h}.txt") for s in ("", "-"))
        d = ((up - down) / (2 * float(h)) - milca[:, k]) / sigma
        print(f"parameter {k}: relative difference of the derivative "
              f"{np.linalg.norm(d) / np.linalg.norm(milca[:, k] / sigma):.1e}")


if sys.argv[1] == "solve":
    k, h = (int(sys.argv[3]), sys.argv[4]) if len(sys.argv) > 4 else (0, "0")
    x = TRUTH.copy()
    if k > 0:
        x[k - 1] += float(h)
    x *= UNIT
    np.savetxt(f"signals_{sys.argv[2]}_{k}_{h}.txt", signals(x, solve(x, int(sys.argv[2]))))
else:
    compare(int(sys.argv[2]), sys.argv[3])
