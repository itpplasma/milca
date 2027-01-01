"""The same surface for MILCA and SFINCS, and the SFINCS output in SI units.

python compare.py write CASE ER NTHETA NZETA LEGENDRE DIR [CHARGE [OWN]]
    input.namelist (SFINCS) and milca.nml (neoclassical_surfaces,
    neoclassical_gradient) in DIR, with CHARGE also a trace of
    tungsten with that charge, whose d ln n/drho is OWN
python compare.py read DIR...      (needs h5py)
    <j.B> [T A/m^2], <Gamma.grad rho> [m^-3 s^-1] and <Q.grad rho> [W/m^3] of electrons and ions
"""
import math
import os
import sys

e, amu, me = 1.602176634e-19, 1.66053906892e-27, 9.1093837015e-31
mp, eps0 = 1.67262192369e-27, 8.8541878128e-12
# Units of SFINCS: 1 m, 1 T, 1e20 m^-3, 1 keV, proton mass, 1 kV
n0, T0 = 1e20, 1e3 * e
v0 = math.sqrt(2 * T0 / mp)
rho = math.sqrt(0.5)
coulomb = 17.0
# Coefficients in s of n [1e20 m^-3] and T = T_e = T_i [keV], file
CASES = {
    "w7x": ({0: 1.0, 1: -1.0}, {0: 3.0, 1: -3.0}, "wout_w7x.nc", 0),
    "qa": ({0: 2.38, 5: -2.38}, {0: 9.45, 1: -9.45}, "wout_qa.nc", 0),
    "qh": ({0: 2.2, 5: -2.2}, {0: 10.0, 1: -10.0}, "wout_qh.nc", -1),
}


def value_and_slope(series):
    """Value and derivative in rho = sqrt(s)"""
    return (sum(c * rho ** (2 * k) for k, c in series.items()),
            sum(2 * k * c * rho ** (2 * k - 1) for k, c in series.items() if k))


def write(case, field, ntheta, nzeta, legendre, directory, charge=0, own=0):
    """field: potential in kV is field * s"""
    density, temperature, equilibrium, helicity = CASES[case]
    (n, dn), (t, dt) = value_and_slope(density), value_and_slope(temperature)
    nu = (4 * math.sqrt(2 * math.pi) * n0 * e**4 * coulomb
          / (3 * (4 * math.pi * eps0) ** 2 * math.sqrt(mp) * T0**1.5) / v0)
    trace = 1e-6 * n
    third = {"Z": f" {charge:g}", "m": f" {183.84 * amu / mp:.12g}", "n": f" {trace:.12g}", "T": f" {t:.12g}",
             "dn": f" {own * trace:.12g}", "dT": f" {dt:.12g}"} if charge else dict.fromkeys(("Z", "m", "n", "T", "dn", "dT"), "")
    os.makedirs(directory, exist_ok=True)
    with open(f"{directory}/input.namelist", "w") as f:
        f.write(f"""&general
RHSMode=1
/
&geometryParameters
geometryScheme=5, VMECRadialOption=0, equilibriumFile="../{equilibrium}", min_Bmn_to_load=0,
VMEC_Nyquist_option=2, inputRadialCoordinate=3, rN_wish={rho:.15g}, inputRadialCoordinateForGradients=3
/
&speciesParameters
Zs=-1 1{third["Z"]}, mHats={me / mp:.12g} {2.014 * amu / mp:.12g}{third["m"]}
nHats={n:.12g} {n:.12g}{third["n"]}, THats={t:.12g} {t:.12g}{third["T"]}
dNHatdrNs={dn:.12g} {dn:.12g}{third["dn"]}, dTHatdrNs={dt:.12g} {dt:.12g}{third["dT"]}
/
&physicsParameters
nu_n={nu:.12g}, Delta={mp * v0 / e:.12g}, alpha=1, dPhiHatdrN={2 * rho * field:.12g}, collisionOperator=0,
includeXDotTerm=.false., includeElectricFieldTermInXiDot=.false., useDKESExBDrift=.true., includePhi1=.false.
/
&resolutionParameters
Ntheta={ntheta}, Nzeta={nzeta}, Nxi={legendre}, Nx=8, NL=6, solverTolerance=1e-8
/
&otherNumericalParameters
/
&preconditionerOptions
/
&export_f
/
""")

    def coefficients(name, series, unit):
        return "".join(f"  {name}({k + 1}) = {c * unit:.12g}\n" for k, c in series.items())

    with open(f"{directory}/milca.nml", "w") as f:
        f.write(f"&neoclassical\n  equilibrium = '../{equilibrium}', s = 0.5, helicity = {helicity}\n"
                + coefficients("density", density, n0)
                + coefficients("electron_temperature", temperature, 1e3)
                + coefficients("ion_temperature", temperature, 1e3)
                + f"  options%ntheta = {ntheta}, options%nzeta = {nzeta}, options%legendre = {legendre}\n"
                + f"  options%logarithms = {coulomb}, {coulomb}, options%symmetry = 0\n"
                + (f"  impurity_charge = {charge:g}, classical = F\n" if charge else "")
                + f"  options%potential = 0, {1e3 * field:.12g}\n/\n"
                + "&gradient\n  m = 0, 1, 0, 1, 1, 2, n = 0, 0, 1, 1, -1, 1\n/\n")


def read(directory):
    import h5py
    with h5py.File(f"{directory}/sfincsOutput.h5") as f:
        last = {k: f[k][()][..., -1].ravel() for k in
                ("FSABjHat", "particleFlux_vm_psiHat", "heatFlux_vm_psiHat")}
        flux = n0 * v0 / (2 * rho * f["psiAHat"][()])
        density = f["nHats"][()] * n0
    print(directory, *(f"{x:.4e}" for x in (
        *(last["FSABjHat"] * e * n0 * v0), *(last["particleFlux_vm_psiHat"] * flux),
        *(last["heatFlux_vm_psiHat"] * flux * 2 * T0))))
    if len(density) > 2:
        print("  tungsten <Gamma.grad rho>/n [1/s]", f"{last['particleFlux_vm_psiHat'][2] * flux / density[2]:.5e}")


if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(sys.argv[2], float(sys.argv[3]), *map(int, sys.argv[4:7]), sys.argv[7],
              *map(float, sys.argv[8:]))
    else:
        for d in sys.argv[2:]:
            read(d)
