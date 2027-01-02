"""Mean of sigma v of slowing beam ions in warm fuel, MILCA against DRESS: folding.py MILCA_CSV

DRESS (pydress 1.0, MIT) draws both velocities and sums its own code of the cross section, the same fit of Bosch and Hale, over
the pairs. Its result is per solid angle of the product, hence 4 pi. The ions are spread over
v^2/(v^3 + v_c^3) from birth to 3/2 T_i with the critical energy of MILCA, which is (3) of docs/beam-fusion.md."""
import csv
import sys

import numpy as np
from dress import dists
from dress.reactions import DDNHe3Reaction, DTNHe4Reaction
from dress.spec import SpectrumCalculator
from scipy.constants import c

np.random.seed(1)
samples, repeats = 1_000_000, 10
print("channel,fast,T_keV,E_keV,MILCA_m3_s,DRESS_m3_s,deviation_percent,standard_error_percent")
worst = []
for r in csv.DictReader(open(sys.argv[1])):
    e, t = float(r["E"]), float(r["Ti"])
    if r["case"] != "warm half" or e not in (50, 100, 200, 400) or t not in (5, 10, 20):
        continue
    for channel, reaction, mine in (("DT", DTNHe4Reaction(), r["rate_DT"]), ("DD n", DDNHe3Reaction(), r["rate_DD_n"])):
        if float(mine) == 0:
            continue
        fast, target = reaction.a, reaction.b
        if channel == "DT" and r["fast"] == "T":
            fast, target = target, fast
        speed = lambda energy: c * np.sqrt(2 * energy / fast.m)
        v = np.linspace(speed(1.5 * t), speed(e), 4001)
        calculator = SpectrumCalculator(reaction, n_samples=samples)
        beam = dists.TabulatedSpeedDistribution(v, v**2 / (v**3 + speed(float(r["critical"])) ** 3), fast, density=1.0)
        plasma = dists.MaxwellianDistribution(t, target, density=1.0)
        rates = []
        for _ in range(repeats):
            a, b = beam.sample(samples), plasma.sample(samples)
            swap = fast is reaction.b and fast is not reaction.a
            calculator.reactant_a.v, calculator.reactant_b.v = (b, a) if swap else (a, b)
            rates.append(4 * np.pi * calculator(bins=np.array([0.0, 1e6])).sum())
        mean, error = np.mean(rates), np.std(rates, ddof=1) / np.sqrt(repeats)
        value = float(mine) / float(r["rest"])
        worst.append(abs(value / mean - 1))
        print(f"{channel},{r['fast']},{t:g},{e:g},{value:.5e},{mean:.5e},{100 * (value / mean - 1):.2f},{100 * error / mean:.2f}")
print(f"# largest deviation {100 * max(worst):.2f} %")
