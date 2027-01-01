"""State of MILCA operating_map recomputed by cfspopcon (MIT), flat profiles.

Usage: cfspopcon_point.py LEDGER. LEDGER: output of operating_map for iter-flat.nml. Density,
temperature and composition are those of the state. Fusion power, bremsstrahlung, the heating that
the confinement law needs and the gain are computed by cfspopcon.
"""
import sys
from importlib.metadata import version

import numpy as np
import xarray as xr
from cfspopcon.formulas.energy_confinement import solve_energy_confinement_scaling_for_input_power
from cfspopcon.formulas.fusion_power import calc_fusion_gain, calc_fusion_power
from cfspopcon.formulas.radiated_power.bremsstrahlung import calc_bremsstrahlung_radiation
from cfspopcon.unit_handling import Quantity, ureg

# iter-flat.nml
VOLUME, IMPURITY, CHARGE, RATIO, HELIUM_TIME = 815.0, 0.0145, 7.0, 0.9, 5.0
MACHINE = dict(plasma_current=15 * ureg.MA, magnetic_field_on_axis=5.3 * ureg.T,
               major_radius=6.2 * ureg.m, areal_elongation=1.7, separatrix_elongation=1.7,
               inverse_aspect_ratio=1 / 3.1, average_ion_mass=2.5 * ureg.amu, triangularity_psi95=0.0,
               separatrix_triangularity=0.0, q_star=3.0)  # the last three do not enter IPB98(y,2)


def first_ledger(path):
    values = {}
    with open(path) as lines:
        for line in lines:
            if line.startswith("# ledger"):
                break
        for line in lines:
            if line.startswith("# balance"):
                return values
            word = line.split()
            values[word[0]] = float(word[1])
    raise SystemExit("no ledger")


milca = first_ledger(sys.argv[1])
n = milca["density_line"]
helium = milca["he4_lost"] * HELIUM_TIME * milca["tau_reduced"] / (n * VOLUME)
fuel = 1 - 2 * helium - CHARGE * IMPURITY
ions = fuel + helium + IMPURITY
zeff = fuel + 4 * helium + CHARGE**2 * IMPURITY
te = milca["w_thermal"] / (1.5 * n * VOLUME * 1.602176634e-22 * (1 + RATIO * ions))

rho = np.linspace(0, 1, 2001)
flat = xr.DataArray(np.ones_like(rho), dims="dim_rho")
grid = xr.DataArray(rho, dims="dim_rho")
fusion, neutron, alpha = calc_fusion_power(
    "DTFusionBoschHale", flat * RATIO * te * ureg.keV, 0.5, flat * fuel * n * ureg.m**-3, grid,
    VOLUME * ureg.m**3)
brem = calc_bremsstrahlung_radiation(grid, flat * n * ureg.m**-3, flat * te * ureg.keV, zeff,
                                     VOLUME * ureg.m**3)


def number(x, unit):
    x = x.data if isinstance(x, xr.DataArray) else x
    return float(x.to(unit).magnitude if isinstance(x, Quantity) else x)


def megawatt(x):
    return number(x, ureg.MW)


print(f"cfspopcon {version('cfspopcon')}: n = {n:.4g} m^-3, Te = {te:.4f} keV, helium {helium:.5f}, "
      f"Zeff {zeff:.4f}\n")
print("| Quantity | MILCA | cfspopcon | ratio - 1 |\n|---|---|---|---|")


def row(name, a, b):
    print(f"| {name} | {a:.4f} | {b:.4f} | {a / b - 1:.1e} |")


row("`p_fusion` [MW]", milca["p_fusion"], megawatt(fusion))
row("`p_charged` [MW]", milca["p_charged"], megawatt(alpha))
row("`p_bremsstrahlung` [MW]", milca["p_bremsstrahlung"], megawatt(brem))
# cfspopcon takes (13) of Stott (2005), where the radiation at ions grows by 1 + 2 T/mc^2. The fit of
# Svensson (1982) has 1 + 1.78 (T/mc^2)^1.34, which MILCA has checked against the cross sections
x = te / 511.0
electrons = 2 * x / (1 + x) * (1 + 2 * x)
exact = (zeff * (1 + 1.78 * x**1.34) + electrons) / (zeff * (1 + 2 * x) + electrons)
row("the same, radiation at ions of Svensson [MW]", milca["p_bremsstrahlung"], megawatt(brem) * exact)
for name in ("factor_ipb98", "factor_ipb98_reduced"):
    time, heating = solve_energy_confinement_scaling_for_input_power(
        confinement_time_scalar=milca[name], average_electron_density=n * ureg.m**-3,
        plasma_stored_energy=milca["w_thermal"] * ureg.MJ, energy_confinement_scaling="ITER98y2",
        **MACHINE)
    auxiliary = megawatt(heating) - megawatt(alpha) - milca["p_ohmic"]
    gain = calc_fusion_gain(fusion, milca["p_ohmic"] * ureg.MW, xr.DataArray(auxiliary) * ureg.MW)
    print(f"| **H = `{name}` = {milca[name]:.4f}** | | | |")
    row("`tau_thermal` [s]", milca["tau_thermal"], number(time, ureg.s))
    row("`loss_thermal` [MW]", milca["loss_thermal"], megawatt(heating))
    row("`p_direct` [MW]", milca["p_direct"], auxiliary)
    row("`gain_input`", milca["gain_input"], number(gain, ureg.dimensionless))
