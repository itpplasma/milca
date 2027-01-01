"""Reflection of an O mode plane wave from a linear density ramp with Meep (finite differences in time).

micromamba create -n meep -c conda-forge pymeep
micromamba run -n meep python -I meep_slab.py

One dimension across the layer, fixed tangential index. Lengths in vacuum wave lengths, frequency 1.
x, y, z of ec_conversion are Z, X, Y here. Output: k0 L, N_y, N_z, nu/omega, resolution, 1 - R.
"""
import cmath
import math
import sys

import meep as mp

mp.verbosity(0)
Y = 0.85


def o_mode(nx, ny, nz):
    """Field of the O mode in vacuum for B along z: wave equation to first order in the density."""
    s2 = 1 - nz**2
    k = nz / (Y * s2 / 2 + math.sqrt((Y * s2 / 2) ** 2 + nz**2))
    s = math.sqrt(s2)
    e2 = (-ny / s, nx / s, 0.0)  # b x n
    e1 = (e2[1] * nz - e2[2] * ny, e2[2] * nx - e2[0] * nz, e2[0] * ny - e2[1] * nx)
    return [a - 1j * k * b for a, b in zip(e1, e2)]


def reflected(kl, ny, nz, nu, resolution, sign=-1):
    length = kl / (2 * math.pi)
    depth = (1 + Y) * length + 2.0
    vacuum, pml = 2.0, 1.0
    size = pml + vacuum + depth  # a conductor behind the evanescent end
    edge = -size / 2 + pml + vacuum
    gyro = lambda x: mp.GyrotropicDrudeSusceptibility(frequency=1.0, gamma=nu, sigma=x, bias=mp.Vector3(0, sign * Y, 0))
    plasma = lambda p: mp.Medium(epsilon=1, E_susceptibilities=[gyro(max(p.z - edge, 0.0) / length)])
    nx = math.sqrt(1 - ny**2 - nz**2)
    e = o_mode(nx, ny, nz)
    # Tangential field of a current sheet: -J/(2 cos) along the layer, -J cos/2 in the plane of incidence
    t = math.hypot(ny, nz)
    along, plane = (-nz / t, ny / t), (ny / t, nz / t)
    es = e[1] * along[0] + e[2] * along[1]
    ep = e[1] * plane[0] + e[2] * plane[1]
    j = [es * nx * a + ep / nx * b for a, b in zip(along, plane)]

    def run(filled, minus=None):
        sim = mp.Simulation(
            cell_size=mp.Vector3(0, 0, size), dimensions=3, resolution=resolution,
            k_point=mp.Vector3(ny, nz, 0), boundary_layers=[mp.PML(pml, direction=mp.Z, side=mp.Low)], Courant=0.35,
            force_complex_fields=True,
            default_material=plasma if filled else mp.Medium(epsilon=1),
            extra_materials=[mp.Medium(epsilon=1, E_susceptibilities=[gyro(1.0)])] if filled else [],
            sources=[mp.Source(mp.GaussianSource(1.0, fwidth=0.1), component=c, center=mp.Vector3(0, 0, -size / 2 + pml + 0.3),
                               amplitude=a) for c, a in ((mp.Ex, j[0]), (mp.Ey, j[1]))])
        flux = sim.add_flux(1.0, 0, 1, mp.FluxRegion(center=mp.Vector3(0, 0, edge - 0.5), direction=mp.Z))
        if minus is not None:
            sim.load_minus_flux_data(flux, minus)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(50, mp.Ex, mp.Vector3(0, 0, edge - 0.5), 1e-9))
        return mp.get_fluxes(flux)[0], sim.get_flux_data(flux)

    incident, data = run(False)
    back, _ = run(True, data)
    return -back / incident


if __name__ == "__main__":
    best = math.sqrt(Y / (1 + Y))
    nu = float(sys.argv[1])
    print("k0L,ny,nz,nu,resolution,converted", flush=True)
    for kl, ny, nz in [(5, 0.0, best), (5, 0.1, best), (5, -0.1, best), (5, 0.0, best + 0.05), (10, 0.0, best - 0.05), (10, 0.1, best)]:
        for resolution in [int(r) for r in sys.argv[2:]]:
            print(f"{kl},{ny},{nz:.6f},{nu},{resolution},{1 - reflected(kl, ny, nz, nu, resolution):.6f}", flush=True)
