"""Deviation of the published laws from measured rows per device (docs/confinement-laws.md).

compare.py TABLE.csv VALUES.csv laws.csv printed-scatter.csv > TABLE.md
TABLE.csv from prepare.py, VALUES.csv from the program confinement_laws on it, laws.csv with the
columns law, scatter, fitted (devices of its fit, separated by blanks).
"""
import csv
import math
import os
import sys
from collections import defaultdict

FEWEST = 5  # discharges of a device in the range of a law
BOTH = 'smaller of both ohmic laws'
STORED = ('tau_ipb98y2', 'tau_iter89p', 'tau_l_thermal')  # laws whose factors the database stores


def mean(x):
    return sum(x)/len(x)


def spread(x):
    return math.sqrt(sum((v - mean(x))**2 for v in x)/max(1, len(x) - 1))


def main():
    rows = list(csv.DictReader(open(sys.argv[1])))
    name = os.path.basename(sys.argv[1])[:-4]
    known = {r['law']: (float(r['scatter']), r['fitted'].split()) for r in csv.DictReader(open(sys.argv[3]))}
    inside, total, every = defaultdict(list), defaultdict(int), defaultdict(list)
    stored, ohmic = defaultdict(list), defaultdict(dict)
    for v in csv.DictReader(open(sys.argv[2])):
        r = rows[int(v['row']) - 1]
        d = (r['device'], r['shot'], math.log(float(r['measured'])/float(v['value'])))
        total[v['law']] += 1
        every[v['law']].append(d)
        if v['law'] in STORED and float(r['check']) > 0:
            stored[v['law']].append(abs(math.log(float(v['value'])/float(r['check']))))
        if float(v['outside']) <= 0:
            inside[v['law']].append(d)
            if 'ohmic' in v['law']:
                ohmic[v['row']][v['law']] = d
    # The ohmic law is the smaller one of its two branches
    for branch in ohmic.values():
        if len(branch) == 2:
            inside[BOTH].append(max(branch.values(), key=lambda d: d[2]))
            total[BOTH] += 1
    print('| Law | Rows in range, all | Device | Discharges | Mean measured over law | Scatter | In the fit | Within twice the scatter of the law |')
    print('|---|---|---|---|---|---|---|---|')
    summary = []
    for law in total:
        scatter, fitted = known.get(law, (0.20, []))
        # Rows of one discharge are not independent: their mean counts once
        shots = defaultdict(list)
        for device, shot, d in inside[law]:
            shots[device, shot].append(d)
        devices = defaultdict(list)
        for (device, _), d in shots.items():
            devices[device].append(mean(d))
        level = {}
        for device in sorted(devices):
            d = devices[device]
            if len(d) < FEWEST:
                continue
            level[device] = mean(d)
            ok = abs(level[device]) <= 2*scatter
            print('| `%s` | %d, %d | %s | %d | %.2f | %.0f %% | %s | %s |' % (
                law, len(inside[law]), total[law], device, len(d), math.exp(level[device]), 100*spread(d),
                'yes' if device in fitted else 'no', 'yes' if ok else '**no**'))
        new = [x for device, x in level.items() if device not in fitted]
        for group, x in (('all', list(level.values())), ('outside of the fit', new)):
            if x:
                summary.append((law, group, len(x), math.sqrt(mean([v*v for v in x])), scatter,
                                sum(abs(v) <= 2*scatter for v in x)))
    print()
    print('| Law | Devices | Number | Root mean square of the level in ln tau | Scatter of the law | Within twice the scatter |')
    print('|---|---|---|---|---|---|')
    for s in summary:
        print('| `%s` | %s | %d | %.2f | %.2f | %d |' % s)
    if stored:
        print('\n| Law | Rows with a stored factor | Within 0.1 % | Deviation, 95 % of the rows | Largest |\n|---|---|---|---|---|')
    for law, d in stored.items():
        d.sort()
        print('| `%s` | %d | %d | %.1e | %.1e |' % (law, len(d), sum(x <= 1e-3 for x in d), d[int(0.95*len(d))], d[-1]))
    shape = defaultdict(list)
    for r in rows:
        if float(r['shaping_factor']) > 0:
            shape[r['device']].append(float(r['shaping_factor']))
    print('\n| Device | Median of the safety factor at 95 % of the flux over the cylindrical one |\n|---|---|')
    for device, x in sorted(shape.items()):
        print('| %s | %.2f |' % (device, sorted(x)[len(x)//2]))
    printed = [p for p in csv.DictReader(open(sys.argv[4])) if p['table'] == name]
    if printed:
        print('\n| Law | Devices | Rows | Printed scatter | Here, equal rows | Here, equal discharges | Here without PBXM | Source |')
        print('|---|---|---|---|---|---|---|---|')
    for p in printed:
        d = [x for x in every[p['law']] if x[0] in p['devices'].split()]
        rms = lambda x: math.sqrt(mean([v*v for v in x]))
        shots = defaultdict(list)
        for device, shot, x in d:
            shots[device, shot].append(x)
        print('| `%s` | %s | %d | %s | %.3f | %.3f | %.3f | %s |' % (
            p['law'], p['devices'], len(d), p['printed'], rms([x[2] for x in d]), rms([mean(x) for x in shots.values()]),
            rms([x[2] for x in d if x[0] != 'PBXM']), p['source']))


main()
