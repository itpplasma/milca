"""Errors of the rule against the nonlinear runs. usage: compare.py OUTPUT..."""
import csv
import math
import statistics
import sys


def show(name, logs):
    if logs:
        rms = math.sqrt(statistics.fmean(x * x for x in logs))
        inside = sum(abs(x) < math.log(2) for x in logs) / len(logs)
        print(f'{name:24} {len(logs):3} median {math.exp(statistics.median(logs)):5.2f}'
              f'  rms factor {math.exp(rms):5.2f}  within 2: {100 * inside:3.0f} %')


for path in sys.argv[1:]:
    rows = list(csv.DictReader(open(path)))
    code = next(c for c in ('cgyro', 'stella', 'published') if f'{c}_heat_e' in rows[0])
    name = rows[0].get('device', 'electron scale' if code == 'published' else code)
    groups = {'': lambda r: True}
    if code == 'stella':
        groups = {' a/Ln < 1': lambda r: r['electrons'] == 'kinetic' and float(r['fprim']) < 1,
                  ' a/Ln >= 1': lambda r: r['electrons'] == 'kinetic' and float(r['fprim']) >= 1,
                  ' adiabatic': lambda r: r['electrons'] == 'adiabatic'}
    for label, member in groups.items():
        for flux in ('heat_i', 'heat_e') if code != 'published' else ('heat_e',):
            # Values below 0.3 are as small as the reading error
            show(name + label + ' ' + flux[-1],
                 [math.log(float(r[flux]) / float(r[f'{code}_{flux}'])) for r in rows
                  if member(r) and float(r[f'{code}_{flux}']) > 0.3 and float(r[flux]) > 0])
