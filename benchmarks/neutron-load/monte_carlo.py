"""Neutrons followed by OpenMC (MIT, github.com/openmc-dev/openmc) against neutron_load.

Usage: python3 monte_carlo.py BUILD DATA CAD, after published.py in the same directory.
DATA: directory with Li6.h5, Li7.h5, Pb206.h5, Pb207.h5, Pb208.h5, Fe56.h5 of FENDL-3.1d
CAD: directory of cad_to_dagmc (MIT, github.com/fusion-energy/cad_to_dagmc), writer of the geometry
Versions of the recorded result: openmc 0.16.0 with dagmc 3.2.4 from conda-forge, cad_to_dagmc
0.16.1, data of github.com/openmc-data-storage/FENDL-3.1d.

The wall of both programs is the same set of triangles. The source is sampled here from the Fourier
coefficients of the equilibrium file, independent of the charts and quadratures of milca.
"""
import csv
import pathlib
import subprocess
import sys
import unittest.mock
import warnings

import h5py
import numpy as np
import openmc
from scipy.interpolate import CubicSpline
from scipy.io import netcdf_file
from scipy.spatial import cKDTree

from published import ARIES, table

here = pathlib.Path(__file__).resolve().parent
ENERGY = 14.08e6
PARTICLES = 10_000_000


def emission(name, rho):
    if name == "demo":
        return (1 - rho**2)**1.7
    return np.interp(rho, *ARIES)


def surfaces(path):
    """(m, n) and splines in rho of the coefficients of R and Z"""
    with netcdf_file(path, mmap=False) as f:
        v = {k: f.variables[k].data.copy() for k in ("xm", "xn", "rmnc", "zmns", "nfp")}
    rho = np.sqrt(np.linspace(0, 1, len(v["rmnc"])))
    return v["xm"], v["xn"], CubicSpline(rho, v["rmnc"]), CubicSpline(rho, v["zmns"]), int(v["nfp"])


def position(shape, rho, theta, phi):
    """R, Z and the volume element R |d(R, Z)/d(rho, theta)|"""
    m, n, r, z, _ = shape
    a = np.outer(theta, m) - np.outer(phi, n)
    c, s = np.cos(a), np.sin(a)
    rc, zs = r(rho), z(rho)
    big, high = (rc * c).sum(1), (zs * s).sum(1)
    det = ((r(rho, 1) * c).sum(1) * (zs * c * m).sum(1)
           + (rc * s * m).sum(1) * (z(rho, 1) * s).sum(1))
    return big, high, big * np.abs(det)


def sample(name, shape, count, rng):
    """Points of birth [m] by rejection"""
    kept, total, top = [], 0, 0
    while total < count:
        rho = rng.random(200_000)
        theta, phi = 2 * np.pi * rng.random((2, 200_000))
        big, high, volume = position(shape, rho, theta, phi)
        w = volume * emission(name, rho)
        top = top or 1.15 * w.max()
        assert w.max() < top
        keep = rng.random(len(w)) * top < w
        kept.append(np.column_stack([big * np.cos(phi), big * np.sin(phi), high])[keep])
        total += keep.sum()
    return np.concatenate(kept)[:count]


def closed(points):
    """Triangles of a closed grid points(ntheta, nphi, 3), and the grid cell of each"""
    nt, nz = points.shape[:2]
    i, j = [k.ravel() for k in np.meshgrid(range(nt), range(nz), indexing="ij")]
    a, b, c, d = [(p % nt) * nz + q % nz
                  for p, q in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))]
    return (points.reshape(-1, 3), np.concatenate([np.column_stack([a, b, c]),
            np.column_stack([a, c, d])]), np.tile(i, 2), np.tile(j, 2))


def revolved(ring, planes):
    phi = 2 * np.pi * np.arange(planes) / planes
    return np.stack([np.outer(ring[:, 0], np.cos(phi)), np.outer(ring[:, 0], np.sin(phi)),
                     np.outer(ring[:, 1], np.ones(planes))], axis=2)


def outward(vertices, triangles):
    a, b, c = (vertices[triangles[:, k]] for k in range(3))
    return triangles if np.einsum("ij,ij", a, np.cross(b, c)) > 0 else triangles[:, [0, 2, 1]]


def write_cad(cad, shells, name):
    """Volume 1 inside of the first shell, volume 2 between the first and the second"""
    for module in ("cadquery", "cadquery.occ_impl", "cadquery.occ_impl.geom",
                   "cadquery.occ_impl.importers", "cadquery.occ_impl.importers.assembly",
                   "cadquery.occ_impl.shapes", "gmsh", "OCP", "OCP.OSD", "OCP.TopAbs",
                   "OCP.TopExp", "OCP.TopoDS"):
        sys.modules.setdefault(module, unittest.mock.MagicMock())
    sys.path.insert(0, cad)
    from cad_to_dagmc.core import vertices_to_h5m
    vertices, solids, start = [], {}, 1
    for v, tri, patch in shells:
        faces = {start + int(p): (tri[patch == p] + sum(map(len, vertices))).tolist()
                 for p in np.unique(patch)}
        start += patch.max() + 1
        vertices.append(100 * v)
        solids.setdefault(len(vertices), {}).update(faces)
        solids[len(vertices) + 1] = dict(faces)
    solids.pop(len(shells) + 1)
    vertices_to_h5m([tuple(x) for x in np.concatenate(vertices)], solids,
                    ["vacuum", "blanket"][:len(shells)], name,
                    implicit_complement_material_tag="black")


def write_source(points, direction):
    born = np.zeros(len(points), dtype=[
        ("r", [("x", "f8"), ("y", "f8"), ("z", "f8")]), ("u", [("x", "f8"), ("y", "f8"),
        ("z", "f8")]), ("E", "f8"), ("time", "f8"), ("wgt", "f8"), ("delayed_group", "i4"),
        ("surf_id", "i4"), ("particle", "i4")])
    for k, axis in enumerate("xyz"):
        born["r"][axis], born["u"][axis] = 100 * points[:, k], direction[:, k]
    born["E"], born["wgt"], born["particle"] = ENERGY, 1, 0  # 0: neutron
    with h5py.File("born.h5", "w") as f:
        f.attrs["filetype"] = np.bytes_("source")
        f.create_dataset("source_bank", data=born)


def transport(name, points, patches, data, blanket):
    """Current of energy [eV per neutron] out of volume 1 through each patch, with its error"""
    library = openmc.data.DataLibrary()
    for f in sorted(pathlib.Path(data).glob("*.h5")):
        library.register_file(f)
    library.export_to_xml("cross_sections.xml")
    black = openmc.Material(name="black")
    black.add_nuclide("Li6", 1.0)
    black.set_density("g/cm3", 1e5)
    lead = openmc.Material(name="blanket")
    for nuclide, share in (("Li6", .153), ("Li7", .017), ("Pb206", .2), ("Pb207", .183),
                           ("Pb208", .434), ("Fe56", .3)):
        lead.add_nuclide(nuclide, share)
    lead.set_density("g/cm3", 8.0)
    model = openmc.Model()
    model.materials = openmc.Materials([black, lead])
    model.materials.cross_sections = "cross_sections.xml"
    model.geometry = openmc.Geometry(openmc.DAGMCUniverse(f"{name}.h5m").bounded_universe())
    rng = np.random.default_rng(1)
    direction = rng.normal(size=(len(points), 3))
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    write_source(points, direction)
    model.settings.source = openmc.FileSource("born.h5")
    model.settings.run_mode = "fixed source"
    model.settings.batches = 20
    model.settings.particles = len(points) // 20
    if not blanket:
        model.settings.cutoff = {"energy_neutron": 13.9e6}
    tally = openmc.Tally(name="wall")
    tally.filters = [openmc.SurfaceFilter(list(range(1, patches + 1))), openmc.CellFromFilter([1]),
                     openmc.EnergyFunctionFilter([0, 2e7], [0, 2e7])]
    tally.scores = ["current"]
    model.tallies = openmc.Tallies([tally])
    with openmc.StatePoint(model.run(output=False)) as result:
        t = result.get_tally(name="wall")
        return t.mean.ravel(), t.std_dev.ravel()


def wall_file(name, vertices, triangles):
    with open(f"{name}.obj", "w") as f:
        f.writelines("v {:.9f} {:.9f} {:.9f}\n".format(*v) for v in vertices)
        f.writelines("f {} {} {}\n".format(*t) for t in triangles + 1)


def tokamak(build, data, cad):
    """Load on panels of the DEMO-like wall, without and with a blanket behind the wall"""
    with open(here / "lion2022_wall.csv") as f:
        corners = np.array([[float(r["x"]), float(r["y"])] for r in csv.DictReader(f)
                            if r["curve"] == "wall"])
    cuts, planes = 4, 160
    ring = np.concatenate([a + np.linspace(0, 1, cuts, endpoint=False)[:, None] * (b - a)
                           for a, b in zip(corners, np.roll(corners, -1, axis=0))])
    middle = np.array([8.9, -0.3])
    unit = (ring - middle) / np.linalg.norm(ring - middle, axis=1)[:, None]
    v, tri, i, _ = closed(revolved(ring, planes))
    tri = outward(v, tri)
    outer, back, k, _ = closed(revolved(ring + 0.8 * unit, planes))
    points = sample("demo", surfaces("wout_demo.nc"), PARTICLES, np.random.default_rng(2))
    write_cad(cad, [(v, tri, i)], "bare.h5m")
    write_cad(cad, [(v, tri, i), (outer, outward(outer, back), k)], "blanket.h5m")
    bare, noise = transport("bare", points, len(ring), data, False)
    full, _ = transport("blanket", points[:PARTICLES // 10], len(ring), data, True)
    area = np.bincount(i, 0.5 * np.linalg.norm(np.cross(v[tri[:, 1]] - v[tri[:, 0]],
                                                        v[tri[:, 2]] - v[tri[:, 0]]), axis=1))
    ends = np.append(ring, ring[:1], axis=0)
    model = milca(build, "demo", 2.037e9, table("wall_r", ring[:, 0]) + table("wall_z", ring[:, 1])
                  + " wall_points=224,4, planes=160, source_points=10,48,4,",
                  lambda r, z: np.argmin([np.abs(np.hypot(r - a[0], z - a[1])
                                                 + np.hypot(r - b[0], z - b[1])
                                                 - np.linalg.norm(b - a))
                                          for a, b in zip(ends, ends[1:])], axis=0))
    report("tokamak", 0.8 * 2.037e9 / ENERGY * 1e-6, bare, noise, area, model)
    print(f"tokamak with blanket: energy through the wall / uncollided {full.sum() / bare.sum():.3f}"
          f", on the panels {(full / bare).min():.3f} to {(full / bare).max():.3f}")


def stellarator(build, data, cad):
    """Load on patches of the wall 0.3 m outside of ARIES-CS, averaged over the six equal parts"""
    shape = surfaces("wout_aries.nc")
    nt, nz, periods = 48, 32, shape[4]
    theta, phi = [k.ravel() for k in np.meshgrid(2 * np.pi * np.arange(nt) / nt, 2 * np.pi
                  * np.arange(nz * periods) / nz / periods, indexing="ij")]

    def edge(t, p):
        r, z, _ = position(shape, np.ones(len(t)), t, p)
        return np.column_stack([r * np.cos(p), r * np.sin(p), z])
    h = 1e-5
    normal = np.cross(edge(theta, phi + h) - edge(theta, phi - h),
                      edge(theta + h, phi) - edge(theta - h, phi))
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    x = edge(theta, phi)
    centre = np.column_stack([8 * np.cos(phi), 8 * np.sin(phi), 0 * phi])
    normal *= np.sign(np.einsum("ij,ij", normal, x - centre))
    v, tri, i, j = closed((x + 0.3 * normal).reshape(nt, nz * periods, 3))
    tri = outward(v, tri)
    patch = (i // 4) * (nz * periods // 4) + j // 4
    points = sample("aries", shape, PARTICLES, np.random.default_rng(3))
    write_cad(cad, [(v, tri, patch)], "bare_aries.h5m")
    bare, noise = transport("bare_aries", points, patch.max() + 1, data, False)
    area = np.bincount(patch, 0.5 * np.linalg.norm(np.cross(
        v[tri[:, 1]] - v[tri[:, 0]], v[tri[:, 2]] - v[tri[:, 0]]), axis=1))
    wall_file("bare_aries", v, tri)
    near = cKDTree(v[tri].mean(1))
    model = milca(build, "aries", 2.355e9, " wall_file='bare_aries.obj',\n"
                  " wall_points=8,4, source_points=6,32,24,",
                  lambda *x: patch[near.query(np.column_stack(x))[1]])

    def fold(q):
        q = q.reshape(nt // 4, periods, nz // 4).mean(1)
        return ((q + q[::-1, ::-1]) / 2)[:, :nz // 8].ravel()
    report("stellarator", 0.8 * 2.355e9 / ENERGY * 1e-6, 1 * fold(bare),
           fold(noise) / np.sqrt(2 * periods), fold(area), fold(model * area) / fold(area))


def milca(build, name, power, wall, patch):
    """Mean load on the patches, patch(r, z) or patch(x, y, z) gives their number"""
    rho = np.linspace(0, 1, 41)
    pathlib.Path(f"mc_{name}.nml").write_text(
        f"&neutrons\n equilibrium='wout_{name}.nc', fusion_power={power},\n{wall}\n"
        + table("rho", rho) + table("emission", emission(name, rho))
        + f" map_file='mc_{name}.txt'\n/\n")
    out = subprocess.run([build / "neutron_load", f"mc_{name}.nml"], capture_output=True, text=True)
    if out.returncode:
        sys.exit(out.stdout + out.stderr)
    m = np.loadtxt(f"mc_{name}.txt")
    place = (np.hypot(m[:, 0], m[:, 1]), m[:, 2]) if name == "demo" else m[:, :3].T
    k = patch(*place)
    return np.bincount(k, m[:, 3] * m[:, 4]) / np.bincount(k, m[:, 3])


def report(name, scale, energy, noise, area, model):
    """scale: MW per eV of a source neutron"""
    q, dq = scale * energy / area, scale * noise / area
    ratio = model / q
    np.savetxt(f"monte_carlo_{name}.csv", np.column_stack([area, model, q, dq]), delimiter=",",
               fmt="%.5g", header="area_m2,model_MW_m2,openmc_MW_m2,openmc_sigma_MW_m2",
               comments="")
    print(f"{name}: {len(q)} patches, largest load {model.max():.3f} (OpenMC {q.max():.3f} +- "
          f"{dq[q.argmax()]:.3f}), least {model.min():.3f} ({q.min():.3f}), mean "
          f"{np.average(model, weights=area):.4f} ({np.average(q, weights=area):.4f})")
    print(f"{name}: ratio median {np.median(ratio):.4f}, {ratio.min():.3f} to {ratio.max():.3f}, "
          f"standard deviation {ratio.std():.4f}, statistics {np.median(dq / q):.4f}")


if __name__ == "__main__":
    warnings.simplefilter("ignore", openmc.IDWarning)
    arguments = pathlib.Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3]
    tokamak(*arguments)
    stellarator(*arguments)
