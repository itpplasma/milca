#!/usr/bin/env python3
"""Power, pulse, volumes and cost of plants against two runs of PROCESS, cfspopcon and published designs.

    python plant.py DEVICE_ENGINEERING large_tokamak_nof.MFILE.DAT helias_5b.MFILE.DAT > plant.csv

Inputs are those of PROCESS or of the publication. Nothing is adjusted to the compared result.
"""
import csv
import math
import re
import subprocess
import sys
import tempfile

from cfspopcon.formulas.plasma_current import resistive_heating as resistive
from cfspopcon.formulas.plasma_current.flux_consumption import flux_consumption, inductances
from cfspopcon.named_options import SurfaceInductanceCoeffs
from cfspopcon.unit_handling import ureg

PROGRAM = sys.argv[1]
ROWS = csv.writer(sys.stdout, lineterminator="\n")


def run(group, **case):
    with tempfile.NamedTemporaryFile("w", suffix=".in") as deck:
        parts = []
        for k, v in case.items():
            values = v if isinstance(v, tuple) else (v,)
            parts += [f"{k}({i})={x!r}" if isinstance(v, tuple) else f"{k}={x!r}" for i, x in enumerate(values, 1)]
        deck.write(f"&{group} title='', {', '.join(parts)} /\n")
        deck.flush()
        text = subprocess.run([PROGRAM, deck.name], check=True, capture_output=True, text=True).stdout
    out = {"shells": [float(x) for x in re.findall(r"volume \[m\^3\]\s+(\S+)", text)]}
    for line in text.splitlines():
        if " +- " in line:
            out[line[2:46].strip()] = float(line[46:58])
        elif "low, median, high" in line or "10^9 $]" in line or "$/MWh]" in line:
            out[line[2:26].strip()] = [float(x) for x in re.findall(r"\d\.\d+E[+-]\d+", line)]
    return out


def mfile(path):
    values = {}
    for line in open(path):
        found = re.search(r"\((\w+)\)_*\s+(-?\d\S*)", line)
        if found:
            values.setdefault(found[1], float(found[2]))
    return values


def row(check, case, milca, reference, source):
    ROWS.writerow([check, case, f"{milca:.5g}", f"{reference:.5g}", f"{100 * (milca / reference - 1):.2f}", source])


ROWS.writerow(["check", "case", "milca", "reference", "deviation_percent", "source"])
for name, p in (("tokamak", mfile(sys.argv[2])), ("Helias 5-B", mfile(sys.argv[3]))):
    neutron, charged, heating = p["p_neutron_total_mw"], p["p_charged_particle_mw"], p["p_hcd_injected_total_mw"]
    pump = p["p_fw_blkt_coolant_pump_mw"] + p["p_div_coolant_pump_mw"]
    gain = 1 + p["p_blkt_multiplication_mw"] / neutron
    case = dict(p_neutron=neutron, p_charged=charged, multiplication=gain, efficiency=0.4,
                pump_share=pump / (gain * neutron + charged + heating),
                pump_efficiency=pump / p["p_coolant_pump_elec_total_mw"],
                p_base=p["p_plant_electric_base_total_mw"] + p["p_tf_electric_supplies_mw"] + p["vachtmw"]
                + p["p_pf_electric_supplies_mw"] + p["p_tritium_plant_elec_mw"])
    if heating > 0:
        case |= dict(p_electron_cyclotron=heating, plug_efficiency=(0.4, heating / p["p_hcd_electric_total_mw"]))
    if "temp_tf_cryo" in p and name == "tokamak":
        cold = float(re.search(r"Total_heat_removal_at_cryogenic.*?\)_*\s+(\d\S+)", open(sys.argv[2]).read())[1])
        case |= dict(p_cold=cold, cold_temperature=p["temp_tf_cryo"], carnot_share=0.13)
    else:
        case["p_base"] += p["p_cryo_plant_electric_mw"]
    got = run("plant", **case)
    row("power", f"{name} heat in the coolant [MW]", got["heat in the coolant [MW]"], p["p_plant_primary_heat_mw"], "PROCESS")
    row("power", f"{name} gross electric [MW]", got["gross electric power [MW]"], p["p_plant_electric_gross_mw"], "PROCESS")
    if name == "tokamak":
        row("power", f"{name} refrigerator [MW]", got["refrigerator [MW]"], p["p_cryo_plant_electric_mw"], "PROCESS")
    row("power", f"{name} net electric [MW]", got["net electric power [MW]"], p["p_plant_electric_net_mw"], "PROCESS")
    row("cost", f"{name} overnight cost, median [10^9 $]", run("plant", **case, maturity="first")["overnight cost [10^9 $]"][1],
        p["concost"] / 1e3, "PROCESS, constructed cost in $ of 1990")

p = mfile(sys.argv[2])
pulse = dict(major_radius=p["rmajor"], minor_radius=p["rminor"], elongation=p["kappa"], current=p["plasma_current"],
             inductive_share=p["f_c_plasma_inductive"], internal_inductance=p["ind_plasma_internal_norm"],
             ejima=p["ejima_coeff"], beta_poloidal=p["beta_poloidal_vol_avg"], lost_flux=0.0,
             flux_swing=abs(p["vs_cs_pf_total_pulse"]), temperature_axis=1e3 * p["temp_plasma_electron_on_axis_kev"],
             density_axis=p["nd_plasma_electron_on_axis"], density_edge=p["nd_plasma_pedestal_electron"],
             temperature_edge=1e3 * p["temp_plasma_pedestal_electron_kev"], peaking=(p["alphat"], p["alphan"]),
             zeff=p["n_charge_plasma_effective_vol_avg"], q_edge=p["q95"])
got = run("pulse", **pulse)
row("pulse", "tokamak flux of the ramp [Wb]", got["flux of the ramp [Wb]"], p["vs_plasma_ramp_required"], "PROCESS")
row("pulse", "tokamak voltage of the flat top [V]", got["voltage of the flat top [V]"], p["v_plasma_loop_burn"], "PROCESS")
got = run("pulse", **pulse | dict(elongation=p["kappa95"]))
row("pulse", "the same with the elongation at 95 % flux", got["voltage of the flat top [V]"], p["v_plasma_loop_burn"], "PROCESS")
# The profile of MILCA ends with the temperature of the pedestal and leaves out the fall outside of it, so that its mean is
# higher. A lower temperature on the axis gives the mean of PROCESS
mean, foot = 1e3 * p["temp_plasma_electron_vol_avg_kev"], 1e3 * p["temp_plasma_pedestal_electron_kev"]
got = run("pulse", **pulse | dict(temperature_axis=foot + (mean - foot) * (1 + p["alphat"])))
row("pulse", "the same with a profile of equal mean temperature", got["voltage of the flat top [V]"], p["v_plasma_loop_burn"], "PROCESS")
# Both codes take the temperature as its mean, which the profile then must reproduce
got = run("pulse", **pulse | dict(temperature_axis=mean, temperature_edge=mean))
row("pulse", "the same with the mean temperature everywhere", got["voltage of the flat top [V]"], p["v_plasma_loop_burn"], "PROCESS")

# The same tokamak in cfspopcon: vertical field of Shafranov, resistance from the mean temperature
shape = dict(inverse_aspect_ratio=p["rminor"] / p["rmajor"], surface_inductance_coefficients=SurfaceInductanceCoeffs.Hirshman)
radius, amperes = p["rmajor"] * ureg.m, p["plasma_current"] * ureg.A
outer = inductances.calc_external_inductance(
    areal_elongation=p["kappa"], beta_poloidal=p["beta_poloidal_vol_avg"], major_radius=radius,
    internal_inductivity=p["ind_plasma_internal_norm"], **shape)
mutual = inductances.calc_vertical_field_mutual_inductance(areal_elongation=p["kappa"], **shape)
inverse = inductances.calc_invmu_0_dLedR(
    areal_elongation=p["kappa"], beta_poloidal=p["beta_poloidal_vol_avg"], external_inductance=outer, major_radius=radius,
    internal_inductivity=p["ind_plasma_internal_norm"], **shape)
vertical = inductances.calc_vertical_magnetic_field(
    areal_elongation=p["kappa"], beta_poloidal=p["beta_poloidal_vol_avg"], external_inductance=outer, major_radius=radius,
    internal_inductivity=p["ind_plasma_internal_norm"], plasma_current=amperes, invmu_0_dLedR=inverse, **shape)
flux = flux_consumption.calc_poloidal_field_flux(mutual, vertical, radius)
resistivity = resistive.calc_neoclassical_loop_resistivity(
    resistive.calc_Spitzer_loop_resistivity(p["temp_plasma_electron_vol_avg_kev"] * ureg.keV),
    p["n_charge_plasma_effective_vol_avg"], resistive.calc_resistivity_trapped_enhancement(p["rminor"] / p["rmajor"]))
volts = resistive.calc_loop_voltage(radius, p["rminor"] * ureg.m, amperes * p["f_c_plasma_inductive"], p["kappa"], resistivity)
got = run("pulse", **pulse)
row("pulse", "tokamak external inductance [uH]", got["external inductance [uH]"], outer.to("uH").magnitude, "cfspopcon")
row("pulse", "tokamak flux of the vertical field [Wb]", got["part from the vertical field [Wb]"], flux.to("Wb").magnitude, "cfspopcon")
row("pulse", "tokamak voltage of the flat top [V]", got["voltage of the flat top [V]"], volts.to("V").magnitude, "cfspopcon")

# Half height of the plasma with the scrape-off layer, mean of the upper and the lower half with the divertor
upper = p["kappa"] * p["rminor"] + p["dz_fw_plasma_gap"] + p["dz_fw_upper"]
lower = p["kappa"] * p["rminor"] + p["dz_xpoint_divertor"] + p["dz_divertor"]
gap = p["dr_shld_blkt_gap"]
shells = run("core_mass", major_radius=p["rmajor"],
             half_axes=(p["rminor"] + p["dr_fw_plasma_gap_inboard"] + p["dr_fw_inboard"], (upper + lower) / 2),
             inside=(p["dr_blkt_inboard"], gap, p["dr_shld_inboard"]), outside=(p["dr_blkt_outboard"], gap, p["dr_shld_outboard"]),
             above=(p["dz_blkt_upper"] / 2, gap, (p["dz_shld_upper"] + p["dz_shld_lower"]) / 2))["shells"]
row("volume", "tokamak blanket [m^3]", shells[0], p["vol_blkt_total_full_coverage"], "PROCESS")
# The run covers 0.64 of the outboard side with shield (fvolso)
row("volume", "tokamak shield, closed [m^3]", shells[2], p["vol_shld_inboard"] + p["vol_shld_outboard"] / 0.64, "PROCESS")

# ITER-FEAT: C_Ejima 0.45, 10 Wb at breakdown, 10 Wb for heating and 20 Wb of burn from Tables II and III.
# Elongation of the separatrix 1.85. Largest swing of all coils 283 Wb in the scenario with 17 MA
got = run("pulse", major_radius=6.2, minor_radius=2.0, elongation=1.85, current=17e6, internal_inductance=0.77,
          ejima=0.45, beta_poloidal=0.7, flux_swing=283.0, lost_flux=0.0, loop_volts=0.075)
row("pulse", "ITER 17 MA, swing of all coils [Wb]", got["flux of the ramp [Wb]"] + 10 + 10 + 20, 283, "IAEA-CSP-8 ITERP/02")

# ARC: multiplication from its total heat. The plug efficiency of its heating is not published, 0.4 is assumed
heat = 708 - 105 - 38.6
got = run("plant", p_neutron=420.0, p_charged=105.0, p_lower_hybrid=25.0, p_ion_cyclotron=13.6, multiplication=heat / 420,
          efficiency=0.4, plug_efficiency=(0.4,) * 5)
row("power", "ARC gross electric [MW]", got["gross electric power [MW]"], 283, "Sorbom 2015")
row("power", "ARC net electric, heating at 40 % only [MW]", got["net electric power [MW]"], 190, "Sorbom 2015")
# ARIES-CS: 183 MW of electric power for the helium pumps, 90 % of it in the helium
neutron, charged = 0.8 * 2440, 0.2 * 2440
got = run("plant", p_neutron=neutron, p_charged=charged, multiplication=1.16, efficiency=0.43, pump_efficiency=0.9,
          pump_share=0.9 * 183 / (1.16 * neutron + charged), maturity="tenth")
row("power", "ARIES-CS heat in the coolant [MW]", got["heat in the coolant [MW]"], 2920, "Najmabadi 2008")
row("power", "ARIES-CS gross electric [MW]", got["gross electric power [MW]"], 0.43 * 2920, "Najmabadi 2008, 43 % of its heat")
row("power", "ARIES-CS net electric, pumps only [MW]", got["net electric power [MW]"], 1000, "El-Guebaly 2008")
got = run("plant", p_neutron=neutron, p_charged=charged, multiplication=1.16, efficiency=0.43, pump_efficiency=0.9,
          pump_share=0.9 * 183 / (1.16 * neutron + charged), p_base=70.0)
row("cost", "ARIES-CS cost of electricity, median [$/MWh]", got["cost of electricity [$/MWh]"[:24].strip()][1], 78,
    "El-Guebaly 2008, $ of 2004")
# DEMO1 of 2016: multiplication 1.25 and efficiency 0.375 are not from the publication
got = run("plant", p_fusion=2037.0, p_electron_cyclotron=50.0, multiplication=1.25, efficiency=0.375)
row("power", "DEMO1 gross electric without pump heat [MW]", got["gross electric power [MW]"], 913, "IAEA FIP/P7-7")
