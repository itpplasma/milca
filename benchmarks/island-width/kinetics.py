# /// script
# requires-python = ">=3.11"
# ///
"""Tables of docs/island-kinetics.md: python3 kinetics.py PATH_TO/benchmark_island_kinetics

Drive of narrow islands against Fig. 8 of Dudkovskaia et al. 2021, doi:10.1088/1361-6587/abea2e,
and marginal widths against the measurements of La Haye et al. 2012, doi:10.1063/1.4729658, read
from Fig. 11 of Dudkovskaia et al. 2023, doi:10.1088/1741-4326/acfe8c.
"""
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

# Poloidal gyroradius and half-width over the minor radius, drive, its product with the half-width
# for wide islands. Reading error 0.3 in the drive, 5e-5 in the half-width
PUBLISHED = [(1e-3, 0.8e-3, 10.7), (2e-3, 1.5e-3, 5.35), (3e-3, 1.7e-3, 2.55),
             (3e-3, 2.1e-3, 3.5), (4e-3, 2.7e-3, 2.6), (5e-3, 3.3e-3, 1.95)]
WIDE = 11.6e-3
# sqrt(eps), full marginal width over the banana width with its range where the figure has one.
# Reading error 0.05
MEASURED = {"DIII-D, q95 = 7": [(0.41, 1.75), (0.417, 1.69), (0.421, 1.91, 1.45, 2.35)],
            "DIII-D, q95 = 4": [(0.479, 3.04, 1.94, 4.2)],
            "NSTX": [(0.53, 3.2), (0.567, 2.42, 1.8, 3.0), (0.595, 2.76), (0.595, 3.17),
                     (0.625, 3.17)]}
# Nominal parameters of the q = 2 surface, not from the paper: eps, gyroradius over minor radius,
# diffusion of 1 m^2/s per transit in gyroradii squared
DEVICES = {"DIII-D, q95 = 7": (0.17, 0.19, 0.0024), "DIII-D, q95 = 4": (0.23, 0.14, 0.0033),
           "NSTX": (0.36, 0.21, 0.00135)}
RATIO = [0.3, 0.5, 0.7, 0.9, 1.2, 1.6, 2.2, 3.0, 4.5]  # gyroradius over half-width


def shares(cases, threads=2):
    text = "".join("&island " + ", ".join(f"{k} = {v}" for k, v in c.items()) + " /\n"
                   for c in cases)
    out = subprocess.run([sys.argv[1]], input=text, capture_output=True, text=True, check=True,
                         env={**os.environ, "OMP_NUM_THREADS": str(threads)}).stdout
    rows = [line.split() for line in out.splitlines()]
    # 3: the potential did not converge to 1e-3
    return [(float(r[1]) if r[0] in "03" else math.nan, r[0] != "0") for r in rows]


def marginal(eps, share):
    """Full width over the banana width where share/width is largest"""
    width = [2/(r*math.sqrt(eps)) for r in RATIO]
    drive = [s/w for (s, _), w in zip(share, width)]
    k = max(range(len(drive)), key=drive.__getitem__)
    if k in (0, len(drive) - 1):
        return f"{'<' if k else '>'} {width[k]:.1f}"
    x = [math.log(width[j]/width[k]) for j in (k - 1, k + 1)]
    y = [drive[j] - drive[k] for j in (k - 1, k + 1)]
    return f"{width[k]*math.exp((y[0]*x[1]**2 - y[1]*x[0]**2)/(2*(y[0]*x[1] - y[1]*x[0]))):.1f}"


def main():
    print("half-width over gyroradius, published share, share for diffusion 1e-2 and 3e-3 of "
          "m |iota' w/iota|, * not converged")
    for radius, half, drive in PUBLISHED:
        cases = [{"eps": 0.1, "collisionality": 1e-3, "gyroradius": radius, "half": half,
                  "drift": 0, "diffusion": d*2*half*(half/radius)**2} for d in (1e-2, 3e-3)]
        print(f"{half/radius:.2f} {drive*half/WIDE:.2f}",
              *(f"{s:.2f}{'*'*bad}" for s, bad in shares(cases, 8)), flush=True)
    print("marginal width over banana width, at rest and moving with the ions")
    jobs = [(name, d, e) for name in DEVICES for d in (1, 2, 5) for e in (0, -2)]

    def run(job):
        eps, radius, one = DEVICES[job[0]]
        return marginal(eps, shares([{"eps": eps, "gyroradius": radius, "half": radius/r,
                                      "diffusion": one*job[1], "electric": job[2]} for r in RATIO]))
    with ThreadPoolExecutor(4) as pool:
        for (name, d, e), width in zip(jobs, pool.map(run, jobs)):
            print(f"{name}, {d} m^2/s, {'ions' if e else 'rest'}: {width}", flush=True)
    for name, points in MEASURED.items():
        print(name, "measured", points)


main()
