"""The rows and the least squares behind ITPA20 and ITPA20-IL, repeated on the public data.

selection.py DB5.2.3.csv STD5.csv

Verdoolaege 2021, section 2.1: the ITER-like subset has q95 from 2.8, elongation b/a 1.3 to 2.2, inverse aspect ratio below 0.5 and
effective charge up to 5. Its table 1 gives the rows per device. Weights: 1/(2 + sqrt(N)/4) for a device with N rows.
"""
import collections
import csv
import sys

import numpy as np

INPUTS = ['IP', 'BT', 'NEL', 'PLTH', 'RGEO', 'DELTA1', 'KAPPAA', 'EPS', 'MEFF']
PRINTED = {'AUG': 1370, 'AUGW': 767, 'CMOD': 45, 'COMPASS': 16, 'D3D': 383, 'JET': 1606, 'JETILW': 855, 'JFT2M': 59, 'JT60U': 100,
           'PBXM': 59}


def read(name):
    with open(name, newline='') as file:
        return list(csv.DictReader(file))


def inside(text, low, high):
    """A missing value does not exclude a row: with the opposite choice 1426 rows are lost."""
    return not text.strip() or float(text) == 0 or low <= float(text) <= high


def fit(name, rows):
    count = collections.Counter(r['TOK'] for r in rows)
    weight = np.array([(2 + count[r['TOK']]**0.5/4)**-0.5 for r in rows])
    x = np.array([[1] + [np.log(abs(float(r[c]))) for c in INPUTS] for r in rows])
    y = np.log([float(r['TAUTH']) for r in rows])
    law = np.linalg.lstsq(x*weight[:, None], y*weight, rcond=None)[0]
    print(f'{name}, {len(rows)} rows: factor {np.exp(law[0]):.4f}, ' + ', '.join(f'{c} {b:.3f}' for c, b in zip(INPUTS, law[1:])))


full = {(r['TOK'], r['SHOT'], r['TIME']): r for r in read(sys.argv[1])}
standard = read(sys.argv[2])
like = []
for row in standard:
    other = full[row['TOK'], row['SHOT'], row['TIME']]
    if float(row['EPS']) < 0.5 and inside(other['Q95'], 2.8, np.inf) and inside(other['KAPPA'], 1.3, 2.2) \
            and inside(other['ZEFF'], -np.inf, 5):
        like.append(row)
found = collections.Counter(r['TOK'] for r in like)
for device in sorted(set(PRINTED) | set(found)):
    if found[device] != PRINTED.get(device, 0):
        print(f'{device}: {found[device]} rows, printed {PRINTED.get(device, 0)}, in the whole table '
              f"{sum(r['TOK'] == device for r in standard)}")
fit('ITPA20', standard)
fit('ITPA20-IL', like)
