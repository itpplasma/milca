"""Thermal fusion rates of MILCA against PROCESS and cfspopcon: compare.py MILCA_CSV > thermal.csv

Fuel ions: 1e20 m^-3 with 60 % D, 20 % T, 20 % He-3. Needs PROCESS and cfspopcon installed."""
import csv
import sys

import numpy as np
from cfspopcon.formulas.fusion_power import fusion_data as pop
from cfspopcon.unit_handling import ureg
from process.core import constants
from process.models.physics import fusion_reactions as pro

n, d, t, h = 1.0e20, 0.6, 0.2, 0.2
rows = list(csv.DictReader(open(sys.argv[1])))
temperature = np.array([float(r["T_keV"]) for r in rows])


def own(name):
    return np.array([float(r[name]) for r in rows])


def process(name):
    c = pro.BoschHaleConstants(**getattr(pro, "REACTION_CONSTANTS_" + name))
    return pro.bosch_hale_reactivity(temperature.copy(), c)


def popcon(name, part=None):
    out = []
    for x in temperature:
        v = pop.REACTIONS[name].calc_rate_coefficient(x * ureg.keV)
        out.append((v if part is None else v[part]).to("m^3/s").item().magnitude
                   if hasattr(v if part is None else v[part], "to")
                   else float((v if part is None else v[part]).pint.to("m^3/s").pint.magnitude))
    return np.array(out)


def rate(sigma, a, b):
    return pro._fusion_rate_density_profile(sigma, a, b, np.full_like(sigma, n), n, n)


table = []


def line(code, quantity, source, milca, other):
    table.append([code, quantity, source] + [f"{100 * (m / o - 1) + 0.0:z.3f}" for m, o in zip(milca, other)])


fit, old = "Bosch and Hale", "Hively 1977"
for name, key in (("DT", "DT"), ("DDn", "DD1"), ("DDp", "DD2"), ("DHe3", "DHE3")):
    line("PROCESS", "<sigma v> " + name, fit, own(name + "_m3_s"), process(key))
for name, key, part in (("DT", "DTFusionBoschHale", None), ("DDn", "DDFusionBoschHale", 2),
                        ("DDp", "DDFusionBoschHale", 1), ("DHe3", "DHe3Fusion", None)):
    line("cfspopcon", "<sigma v> " + name, fit, own(name + "_m3_s"), popcon(key, part))
for name, key, part in (("DT", "DTFusionHively", None), ("DDn", "DDFusionHively", 2),
                        ("DDp", "DDFusionHively", 1)):
    line("cfspopcon", "<sigma v> " + name, old, own(name + "_m3_s"), popcon(key, part))

dt = np.array([pro._dt_power_densities(x) for x in rate(process("DT"), d, t)])
he = np.array([pro._dhe3_power_densities(x) for x in rate(process("DHE3"), d, h)])
line("PROCESS", "power DT", "masses", own("DT_MW_m3"), dt[:, 0])
line("PROCESS", "power DHe3", "masses", own("DHe3_MW_m3"), he[:, 0])
share = pro._deuterium_branching_trit_ratio(temperature)
dn = np.array([pro._dd_helion_power_densities(x, b)
               for x, b in zip(rate(process("DD1"), d, d), share)])
dp = np.array([pro._dd_triton_power_densities(x, b)
               for x, b in zip(rate(process("DD2"), d, d), share)])
line("PROCESS", "power DDn", "as in the code", own("DDn_MW_m3"), dn[:, 0])
line("PROCESS", "power DDp", "as in the code", own("DDp_MW_m3"), dp[:, 0])
# Half of n_D^2 pairs for each branch
half = np.array([pro._dd_helion_power_densities(x, 0.5) for x in rate(process("DD1"), d, d)])
other = np.array([pro._dd_triton_power_densities(x, 0.5) for x in rate(process("DD2"), d, d)])
line("PROCESS", "power DDn", "half of the pairs", own("DDn_MW_m3"), half[:, 0])
line("PROCESS", "power DDp", "half of the pairs", own("DDp_MW_m3"), other[:, 0])
line("PROCESS", "power of the neutrons", "half of the pairs", own("neutrons_MW_m3"), dt[:, 2] + half[:, 2])
unit = pop.REACTIONS["DDFusionBoschHale"]
both = []
for x in temperature:
    v = unit.calc_power_density(x * ureg.keV)
    v = v if hasattr(v, "to") else v.pint
    v = v.to("MW*m^3")
    both.append(float(getattr(v, "magnitude", None) if hasattr(v, "magnitude") else v.pint.magnitude))
line("cfspopcon", "power DD", fit, own("DDn_MW_m3") + own("DDp_MW_m3"), (n * d) ** 2 * np.array(both))

print(",".join(["code", "quantity", "data"] + [f"{x:g}_keV" for x in temperature]))
for r in table:
    print(",".join(r))
j = 1.0e3 * constants.ELECTRON_CHARGE
print("PROCESS reaction energies [keV]: D-T", constants.D_T_ENERGY / j, "alpha", constants.DT_ALPHA_ENERGY / j,
      "D-D n", constants.DD_HELIUM_ENERGY / j, "D-D p", constants.DD_TRITON_ENERGY / j,
      "D-He3", constants.D_HELIUM_ENERGY / j, file=sys.stderr)
