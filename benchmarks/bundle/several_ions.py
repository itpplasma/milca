"""Surfaces of a run of milca_bundle with several kinds of ions in SFINCS, which solves the same drift-kinetic equation
with its own grids in angle, pitch and speed.

python several_ions.py write DECK DIR NTHETA LEGENDRE NX    input.namelist in DIR from a neoclassical_K_N.nml
python several_ions.py read DIR                             (needs h5py) <j.B> [T A/m^2], fluxes of each species

DIR lies next to the equilibrium file. Set options%logarithms = 17, 17 in DECK for the same collisions in both codes.
"""
import math
import os
import re
import sys

e, amu, me = 1.602176634e-19, 1.66053906892e-27, 9.1093837015e-31
mp, eps0 = 1.67262192369e-27, 8.8541878128e-12
# Units of SFINCS: 1 m, 1 T, 1e20 m^-3, 1 keV, proton mass, 1 kV
n0, T0, coulomb = 1e20, 1e3 * e, 17.0
v0 = math.sqrt(2 * T0 / mp)


def values(text, name):
    found = re.search(re.escape(name) + r"\s*=\s*((?:[-+.\dE]+[\s,]*)+)", text)
    return [float(x) for x in re.findall(r"[-+.\dE]+", found[1])] if found else None


def boozer(path, s, points=512, modes=40):
    """iota, G, I, psi at the edge and the cosine and sine modes of |B| over the poloidal Boozer angle on the surface s of an
    axisymmetric wout, without the charts of MILCA. Stops unless the Jacobian of the shape is that of the field."""
    import netCDF4
    import numpy as np
    from scipy.interpolate import CubicSpline
    f = netCDF4.Dataset(path)
    table = lambda k: np.array(f[k][:], float)
    full = np.linspace(0, 1, int(f["ns"][...]))
    half = (full[1:] + full[:-1]) / 2
    xm = table("xm")
    at = lambda k, grid=full[1:], d=0: CubicSpline(grid, table(k)[1:])(s, d)
    iota, g = float(at("iotas", half)), float(at("bvco", half))
    psi = table("phi")[-1] / (2 * np.pi) * float(f["signgs"][...])
    t = 2 * np.pi * np.arange(points) / points
    c, n = np.cos(np.outer(t, xm)), np.sin(np.outer(t, xm))
    r = c @ at("rmnc") + n @ at("rmns")
    r_t, z_t = c @ (xm * at("rmns")) - n @ (xm * at("rmnc")), c @ (xm * at("zmns")) - n @ (xm * at("zmnc"))
    r_s, z_s = c @ at("rmnc", d=1) + n @ at("rmns", d=1), n @ at("zmns", d=1) + c @ at("zmnc", d=1)
    ls, lc = at("lmns", half), at("lmnc", half)
    along, squeeze = n @ ls + c @ lc, 1 + c @ (xm * ls) - n @ (xm * lc)
    jacobian = psi * squeeze * r**2 / g
    if abs(r * (r_t * z_s - r_s * z_t) / jacobian - 1).max() > 3e-4:
        sys.exit("the surfaces and the field of the equilibrium do not belong together")
    upper, metric = iota * g / (squeeze * r**2), r_t**2 + z_t**2
    i = (upper * metric).mean()
    b = np.sqrt((g / r) ** 2 + upper**2 * metric)
    slope = (upper * metric - i * squeeze) / (g + iota * i)
    k = np.fft.fftfreq(points, 1 / points)
    shift = np.fft.fft(slope)
    shift[0], shift[1:] = 0, shift[1:] / (1j * k[1:])
    angle, weight = t + along + iota * np.fft.ifft(shift).real, (squeeze + iota * slope) / points
    return iota, g, i, psi, [(b * weight).sum()] + [2 * (b * np.cos(m * angle) * weight).sum() for m in range(1, modes + 1)], \
        [0.0] + [2 * (b * np.sin(m * angle) * weight).sum() for m in range(1, modes + 1)]


def write(deck, directory, ntheta, legendre, nx):
    text = open(deck).read()
    s, = values(text, "s")
    rho = math.sqrt(s)
    charge, mass = values(text, "options%ion_charge"), values(text, "options%ion_mass")
    density, temperature = [values(text, "\n  density")], [values(text, "electron_temperature")]
    for k in range(len(charge)):
        density.append(values(text, f"options%ion_density(:2, {k + 1})"))
        temperature.append(values(text, f"options%ion_temperature(:2, {k + 1})"))
    at = lambda lines, unit: " ".join(f"{(a + b * s) / unit:.15g}" for a, b in lines)
    slope = lambda lines, unit: " ".join(f"{2 * rho * b / unit:.15g}" for a, b in lines)
    nu = (4 * math.sqrt(2 * math.pi) * n0 * e**4 * coulomb
          / (3 * (4 * math.pi * eps0) ** 2 * math.sqrt(mp) * T0**1.5) / v0)
    path = os.path.join(os.path.dirname(os.path.abspath(deck)), re.search(r"equilibrium = '(.*)'", text)[1])
    iota, g, i, psi, cosine, sine = boozer(path, s)
    modes = "\n".join(f"boozer_bmnc({m},0)={c:.12g}, boozer_bmns({m},0)={d:.12g}" for m, (c, d) in enumerate(zip(cosine, sine))
                      if m == 0 or max(abs(c), abs(d)) > 1e-7 * cosine[0])
    with open(f"{directory}/input.namelist", "w") as f:
        f.write(f"""&general
RHSMode=1
/
&geometryParameters
geometryScheme=13, Nperiods=1, psiAHat={psi:.15g}, aHat=1, GHat={g:.15g}, IHat={i:.15g}, iota={iota:.15g},
inputRadialCoordinate=3, rN_wish={rho:.15g}, inputRadialCoordinateForGradients=3
{modes}
/
&speciesParameters
Zs=-1 {" ".join(f"{z:.15g}" for z in charge)}
mHats={me / mp:.12g} {" ".join(f"{m * amu / mp:.12g}" for m in mass)}
nHats={at(density, n0)}
THats={at(temperature, 1e3)}
dNHatdrNs={slope(density, n0)}
dTHatdrNs={slope(temperature, 1e3)}
/
&physicsParameters
nu_n={nu:.12g}, Delta={mp * v0 / e:.12g}, alpha=1, dPhiHatdrN=0, collisionOperator=0,
includeXDotTerm=.false., includeElectricFieldTermInXiDot=.false., useDKESExBDrift=.true., includePhi1=.false.
/
&resolutionParameters
Ntheta={ntheta}, Nzeta=1, Nxi={legendre}, Nx={nx}, NL=6, solverTolerance=1e-12
/
&otherNumericalParameters
/
&preconditionerOptions
preconditioner_species=0, preconditioner_x=0, preconditioner_xi=0, preconditioner_theta=0
/
&export_f
/
""")


def read(directory):
    import h5py
    with h5py.File(f"{directory}/sfincsOutput.h5") as f:
        last = {k: f[k][()][..., -1].ravel() for k in
                ("FSABjHat", "particleFlux_vm_psiHat", "heatFlux_vm_psiHat")}
        flux = n0 * v0 / (2 * f["rN"][()] * f["psiAHat"][()])
    print(directory, f"{last['FSABjHat'][0] * e * n0 * v0:.5e}",
          *(f"{x:.4e}" for x in (*(last["particleFlux_vm_psiHat"] * flux), *(last["heatFlux_vm_psiHat"] * flux * 2 * T0))))


if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:7]))
    else:
        for d in sys.argv[2:]:
            read(d)
