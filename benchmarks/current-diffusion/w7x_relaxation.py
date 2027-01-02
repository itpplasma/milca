#!/usr/bin/env python3
"""Relaxation time of the current of two W7-X discharges with constant electron cyclotron heating, measured and
calculated with THRIFT (L. van Ham et al., Nucl. Fusion 65 (2025) 036001, table 1), against current_diffusion.

The profiles are not published as numbers. T_e is read from figures 4 and 5 on the axis and at half the minor radius.
Curves edge + (axis - edge)(1 - rho^a)^b through both points are taken, b = 2 unless stated.

Usage: w7x_relaxation.py WOUT PATH/current_diffusion OUTPUT_DIRECTORY    (standard configuration, no current)
"""
import csv
import math
import pathlib
import subprocess
import sys

MU0 = 4e-7 * math.pi
MAJOR, MINOR = 5.5, 0.53
# measured and THRIFT relaxation time [s], its error, time of constant heating [s], T_e on the axis and at half radius,
# T_i on the axis [eV], n_e [m^-3]
CASES = {
    '20180828.30': (12.76, 0.36, 13.22, 20, 5800, 1300, 1500, 3e19),
    '20180906.13': (12.16, 0.07, 11.09, 14, 1200, 650, 1400, 4e19),
}
EDGE = 14.0  # [eV], lower limit in the calculation with THRIFT


def fit(times, currents):
    """tau of the least squares fit I_end (1 - exp(-t/tau)), as in the paper"""
    def rest(tau):
        shape = [1 - math.exp(-t / tau) for t in times]
        end = sum(s * i for s, i in zip(shape, currents)) / sum(s * s for s in shape)
        return sum((end * s - i)**2 for s, i in zip(shape, currents)), end
    low, high = 0.1, 200.0
    for _ in range(200):
        a, b = low + (high - low) / 3, high - (high - low) / 3
        low, high = (low, b) if rest(a)[0] < rest(b)[0] else (a, high)
    return low, rest(low)[1]


def run(program, wout, directory, case, width=2, half=1.0, place=0.5, edge=EDGE, charge=1.0, drive='gradient', outside=1.0):
    _, _, _, duration, axis, middle, ion, density = CASES[case]
    middle *= half
    power = math.log(1 - ((middle - edge) / (axis - edge))**(1 / width)) / math.log(place)
    rho = [k / 40 for k in range(41)]
    electron = [edge + (axis - edge) * max(0.0, 1 - r**power)**width for r in rho]
    ions = [edge + (ion - edge) * (1 - r * r) for r in rho]
    # Only its shape matters: uniform or as the pressure gradient times the square root of the radius
    current = [1e4] * 41
    if drive == 'gradient':
        total = [e + i for e, i in zip(electron, ions)]
        current = [0.0] + [math.sqrt(rho[k]) * 10 * (total[k - 1] - total[min(k + 1, 40)]) for k in range(1, 41)]
    inductance = outside * MU0 * MAJOR * (math.log(8 * MAJOR / MINOR) - 2)
    listed = lambda values: ', '.join(f'{v:.9g}' for v in values)
    (directory / 'w7x.nml').write_text(f"""&diffusion equilibrium = '{wout}', duration = {duration}, outputs = 100
  hold_current = F, start_without_current = T, bootstrap = F, external_inductance = {inductance:.6e}
  knots = {listed(r * r for r in rho)}
  density = 41*{density}, effective_charge = {charge}
  electron_temperature = {listed(electron)}
  ion_temperature = {listed(ions)}
  driven_current = {listed(current)}, profiles_file = 'w7x_end.nml' /
""")
    text = subprocess.run([program, 'w7x.nml'], cwd=directory, check=True, capture_output=True, text=True).stdout
    rows = [line.split() for line in text.splitlines() if not line.startswith('#')]
    return fit([float(r[0]) for r in rows], [float(r[1]) for r in rows])[0], electron[32]


def main():
    wout, program, directory = (pathlib.Path(x).resolve() for x in sys.argv[1:4])
    table = []
    for case, (measured, error, thrift, *_) in CASES.items():
        variants = [(f'b = {b}', dict(width=b)) for b in (1.5, 2, 4)]
        variants += [('second point at 0.6 a', dict(place=0.6)), ('second point at 0.7 a', dict(place=0.7)),
                     ('second point 10 % hotter', dict(half=1.1)), ('100 eV at the edge', dict(edge=100.0)),
                     ('Z_eff = 1.5', dict(charge=1.5)), ('uniform driven current', dict(drive='uniform')),
                     ('inductance outside +10 %', dict(outside=1.1))]
        for name, options in variants:
            tau, outer = run(program, wout, directory, case, **options)
            table.append([case, name, f'{outer:.0f}', f'{tau:.2f}', measured, error, thrift])
    with open(directory / 'w7x_relaxation.csv', 'w', newline='') as f:
        out = csv.writer(f)
        out.writerow(['discharge', 'profile', 'T_e at 0.8 a [eV]', 'tau [s]', 'measured [s]', 'its error [s]', 'THRIFT [s]'])
        out.writerows(table)


if __name__ == '__main__':
    main()
