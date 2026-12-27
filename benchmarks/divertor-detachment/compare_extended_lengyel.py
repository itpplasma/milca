"""Compares the program with github.com/cfs-energy/extended-lengyel (MIT, commit 86af1257).

field line: its differential equations, integrated from the layer to the upstream end with the
  target heat flux and the concentration of the program. Same physics, other method.
fast solver: its solver, with temperatures from conduction without radiation and the effective
  charge of the temperature at the divertor entrance.
fast formula: the concentration of that solver with the temperatures and the effective charge of
  the program, which shows that both simplifications explain the difference.
Both use the cooling rates of Mavrin (2017) as given in radas.
"""

import itertools
from math import pi, sqrt

import numpy as np
from cfspopcon.unit_handling import magnitude_in_units, ureg
from extended_lengyel.extended_lengyel_model.convective_loss_fits import (
    fit_parameters, temperature_fit_function)
from extended_lengyel.extended_lengyel_model.Lengyel_model_core import (
    CzLINT_integrator, Mean_charge_interpolator)
from extended_lengyel.extended_lengyel_model.Lengyel_model_extended_S import (
    run_extended_lengyel_model_with_S_correction as formula)
from extended_lengyel.extended_lengyel_model.Lengyel_model_extended_S_Zeff import (
    run_extended_lengyel_model_with_S_and_Zeff_correction as fast)
from extended_lengyel.initialize import calc_Goldston_kappa_z
from extended_lengyel.mavrin_data import MavrinData
from extended_lengyel.spatial_lengyel_model.spatial_lengyel_ode import (
    spatial_lengyel_change_in_state_vector as right_side)
from radas.mavrin_reference.read_mavrin_data import (
    compute_Mavrin_polynomial_fit_single as polynomial)
from scipy.constants import electron_mass, elementary_charge, epsilon_0
from scipy.integrate import solve_ivp

from program import run

FULL = {"N": "nitrogen", "Ne": "neon", "Ar": "argon"}
NE_TAU = 0.5e17
SHEATH, MASS, LENGTH, DIVERTOR = 8.0, 2.0141, 20.0, 5.0
# Coulomb logarithm at which the conductivity of the program is the 2390 W/(m eV^(7/2)) of that
# code, inverse of spitzer_kappa0 in gen/gen_edge_background.f90.
COULOMB_LOG = (0.9574614729634384 * (4 * pi * epsilon_0) ** 2
               / (sqrt(electron_mass) * elementary_charge**0.5 * 2390.0))
DATA = MavrinData()


class Rates:
    """Cooling rate of one species in the form the reference code asks for."""

    def __init__(self, coefficients):
        self.coefficients = coefficients
        self.radiative_power_coeff = self

    def unitless_eval(self, _, temperature):
        return polynomial(temperature, NE_TAU, coeff=self.coefficients)


def layer(name, temperature):
    return float(temperature_fit_function(temperature * ureg.eV, **fit_parameters(name)))


def main():
    cases, keys = [], []
    for s, q, n, b, t in itertools.product(FULL, (2e8, 6e8), (2.5e19, 5e19), (1.0, 3.0),
                                           (3.0, 5.0, 10.0)):
        keys.append((s, q, n, b, t))
        cases.append(({"flux": q, "density": n, "length": LENGTH, "length_divertor": DIVERTOR,
                       "expansion": b, "species": s, "target_temperature": t,
                       "ion_mass": MASS, "coulomb_log": COULOMB_LOG}, None))
    ours = run(cases)
    line, quick, exact = [], [], []
    print("# species flux density expansion T_t | c program, ratios of c for solver and formula, "
          "ratios flux, density, temperature of the field line")
    for (s, q, n, b, t), o in zip(keys, ours):
        species = next(k for k in DATA.datasets if k.name.lower() == FULL[s])
        d = DATA.datasets[species]
        c = o.get("concentration", 0)
        if c <= 0:
            continue
        fmom, fpow, fdens = (layer(k, t) for k in ("fmom", "fpow", "fdens"))
        charge = polynomial(30.0, NE_TAU, coeff=d.mean_charge_coeffs)
        state = [o["target_flux"] / (1 - fpow), o["target_density"] / fdens,
                 2 * t * fdens / (1 - fmom)]
        zeff = 1 + charge * (charge - 1) * c
        arguments = (c, 2390.0, zeff, Rates(d.Lz_coeffs))
        for span, widening in (((0, DIVERTOR), b), ((DIVERTOR, LENGTH), 1)):
            state = solve_ivp(right_side, span, state, args=arguments, method="LSODA", rtol=1e-9,
                              atol=[1.0, 1e9, 1e-9]).y[:, -1]
            state[0] *= widening
        line.append([state[0] / q, state[1] / n, state[2] / o["upstream_temperature"]])
        rates = CzLINT_integrator.from_list([species], [1.0], DATA, NE_TAU * ureg.s / ureg.m**3)
        mean = Mean_charge_interpolator.from_list([species], DATA, NE_TAU * ureg.s / ureg.m**3)
        same = formula(
            q_parallel=q * ureg.W / ureg.m**2, divertor_broadening_factor=b,
            kappa_e0=2390.0 * ureg.W / (ureg.m * ureg.eV**3.5), kappa_z=calc_Goldston_kappa_z(zeff),
            parallel_heat_flux_at_cc_interface=o["target_flux"] / (1 - fpow) * ureg.W / ureg.m**2,
            separatrix_electron_density=n / ureg.m**3,
            separatrix_electron_temp=o["upstream_temperature"] * ureg.eV,
            electron_temp_at_cc_interface=2 * t * fdens / (1 - fmom) * ureg.eV,
            divertor_entrance_electron_temp=o["divertor_temperature"] * ureg.eV,
            CzLINT_for_seed_impurities=rates, CzLINT_for_fixed_impurities=CzLINT_integrator.empty())
        exact.append(float(magnitude_in_units(same[0], ureg.dimensionless)) / c)
        other = fast(
            target_electron_temp=t * ureg.eV, separatrix_electron_density=n / ureg.m**3,
            q_parallel=q * ureg.W / ureg.m**2, divertor_broadening_factor=b,
            parallel_connection_length=LENGTH * ureg.m, divertor_parallel_length=DIVERTOR * ureg.m,
            kappa_e0=2390.0 * ureg.W / (ureg.m * ureg.eV**3.5),
            electron_temp_at_cc_interface=2 * t * fdens / (1 - fmom) * ureg.eV,
            SOL_momentum_loss_fraction=fmom, SOL_power_loss_fraction_in_convection_layer=fpow,
            ion_mass=MASS * ureg.amu, sheath_heat_transmission_factor=SHEATH,
            CzLINT_for_seed_impurities=rates, mean_charge_for_seed_impurities=mean)
        quick.append(float(magnitude_in_units(other[0], ureg.dimensionless)) / c)
        print(f"{s:3s}{q:9.1e}{n:9.1e}{b:5.1f}{t:6.1f} |{c:9.5f}{quick[-1]:7.3f}{exact[-1]:8.4f} "
              + " ".join(f"{x:9.6f}" for x in line[-1]))
    line = np.array(line)
    print(f"field line: {len(line)} states, largest difference in flux, density, temperature "
          f"{abs(line - 1).max(0)}")
    print(f"fast solver over program: median {np.median(quick):.3f}, range {min(quick):.3f} to "
          f"{max(quick):.3f}")
    print(f"fast formula over program: {min(exact):.4f} to {max(exact):.4f}")


if __name__ == "__main__":
    main()
