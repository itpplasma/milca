"""Beam-target fusion of MILCA against Jassby's figure and PROCESS: compare.py MILCA_CSV JASSBY_CSV"""
import csv
import sys

import numpy as np
from process.core import constants
from process.models.physics import fusion_reactions as pro

rows = list(csv.DictReader(open(sys.argv[1])))
for r in rows:
    for k in r:
        if k not in ("case", "fast"):
            r[k] = float(r[k])


def pick(case, fast, te, e):
    return next(r for r in rows if r["case"] == case and r["fast"] == fast and r["Te"] == te and r["E"] == e)


print("compared,fast,T_keV," + ",".join(f"{e:g}_keV" for e in (50, 100, 125, 150, 200, 250, 300, 400, 500)))
figure = {float(r["E0_keV"]): r for r in csv.DictReader(open(sys.argv[2]))}
for te in (2, 3, 4, 5, 7, 10, 20, 50):
    line = []
    for e in (50, 100, 125, 150, 200, 250, 300, 400, 500):
        q = figure.get(e, {}).get(f"Te_{te}")
        line.append(f"{100 * (pick('cold tritium', 'D', te, e)['Q_DT'] / float(q) - 1):.1f}" if q else "")
    print(f"Q of Jassby,D,{te}," + ",".join(line))



def bosch_hale(square):
    """D-T cross section [cm^2], Table IV of Nucl. Fusion 32, 611, for twice the energy per mass [keV/u]"""
    d, t = constants.M_DEUTERON_AMU, constants.M_TRITON_AMU
    e = 0.5 * square * d * t / (d + t)
    if e < 0.5:
        return 0.0
    if e <= 530:
        s = np.polyval([0, 5.2002e4, 2.050e6, 7.454e8, 6.927e4], e) / np.polyval(
            [1.728e-4, 6.981e-5, -9.95e-1, 6.38e1, 1], e)
    else:
        s = -1.4714e6 / np.polyval([8.5184e-14, -1.0748e-9, 4.7983e-6, -8.4127e-3, 1], e)
    return 1e-27 * s / (e * np.exp(34.3827 / np.sqrt(e)))


untraced = pro._beam_fusion_cross_section
mass = {"D": constants.M_DEUTERON_AMU, "T": constants.M_TRITON_AMU}
for what in ("same slowing down and cross section", "same slowing down", "own slowing down", "own, warm"):
    pro._beam_fusion_cross_section = bosch_hale if "cross section" in what else untraced
    for fast in ("D", "T"):
        for te in (5, 7, 10, 20):
            line = []
            for e in (50, 100, 125, 150, 200, 250, 300, 400, 500):
                r = pick("warm half" if what == "own, warm" else "cold half", fast, te, e)
                if "same" in what:
                    speed = np.sqrt(2 * r["critical"] * constants.KILOELECTRON_VOLT / (mass[fast] * constants.ATOMIC_MASS_UNIT))
                    other = pro.beam_reaction_rate_coefficient(mass[fast], speed, e)
                    mine = r["rate_DT"] / (np.log(1 + (e / r["critical"]) ** 1.5) / 3)
                else:
                    # 1 A in 1 m^3: alpha power over the energy of one alpha particle per ion
                    n, zeff = r["n"], 0.5 / constants.M_DEUTERON_AMU + 0.5 / constants.M_TRITON_AMU
                    _, _, p = pro.beam_fusion(1.0, 1.5, 5.0, 1.0, n, n, r["ln_e"], e, 0.5, 0.5,
                                              float(fast == "T"), te, 1.0, zeff)
                    other = p * 1e6 / constants.DT_ALPHA_ENERGY * constants.ELECTRON_CHARGE
                    mine = 0.5 * n * r["tau_s"] * r["rate_DT"]
                line.append(f"{100 * (mine / other - 1):.{3 if 'cross section' in what else 1}f}")
            print(f"PROCESS {what},{fast},{te}," + ",".join(line))
