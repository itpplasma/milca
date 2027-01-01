"""Does the error of a scaling law grow outside of its data as the chain of models assumes?

outside.py STD5.csv

The chain multiplies the error of a relation by 1 + d, d the largest distance outside of the tested range of one
input in half widths of its logarithmic range. Here the one to eight devices at either end of one input are left
out, a power law is fitted to the others and predicts them. Nothing of the rule is fitted to the result.
"""
import csv
import sys

import numpy as np

RANGED = ['IP', 'BT', 'NEL', 'PLTH', 'RGEO']
INPUTS = RANGED + ['KAPPAA', 'EPS', 'MEFF']
SIGMA = 0.2  # error of the accuracy class C, which all H-mode laws of the tables have
BINS = [(-1, 0), (0, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 1), (1, 4)]


def left_out(x, y, device):
    """(device, mean deviation in ln tau, mean distance) of every device of every split"""
    devices = sorted(set(device))
    mean = {d: x[device == d].mean(0) for d in devices}
    result = []
    for column in range(len(RANGED)):
        order = sorted(devices, key=lambda d: mean[d][column])
        for count in range(1, 9):
            for out in (order[:count], order[-count:]):
                fit = ~np.isin(device, out)
                weight = np.array([(device == d).sum()**-0.5 for d in device[fit]])
                matrix = np.column_stack([np.ones(fit.sum()), x[fit]])
                law = np.linalg.lstsq(matrix*weight[:, None], y[fit]*weight, rcond=None)[0]
                ranged = x[:, :len(RANGED)]
                low, high = ranged[fit].min(0), ranged[fit].max(0)
                for d in out:
                    own = device == d
                    beyond = np.maximum(np.maximum(low - ranged[own], ranged[own] - high), 0)/((high - low)/2)
                    result.append((d, (y[own] - law[0] - x[own]@law[1:]).mean(), beyond.max(1).mean()))
    return result


def growth(cases, devices, constants=(SIGMA,)):
    """(s, g) of the error s (1 + g d) with the largest likelihood, every device with the same weight"""
    s, g = np.meshgrid(constants, np.linspace(0, 8, 161), indexing='ij')
    total = np.zeros(s.shape)
    for d in devices:
        own = np.array([c[1:] for c in cases if c[0] == d])
        sigma = s[..., None]*(1 + g[..., None]*own[:, 1])
        total -= (np.log(sigma) + (own[:, 0]/sigma)**2/2).mean(-1)
    best = total.argmax()
    return s.flat[best], g.flat[best]


def main():
    rows = list(csv.DictReader(open(sys.argv[1], encoding='latin1')))
    device = np.array([r['TOK'].strip() for r in rows])
    x = np.log(np.abs(np.array([[float(r[c]) for c in INPUTS] for r in rows])))
    y = np.log(np.array([float(r['TAUTH']) for r in rows]))
    cases = left_out(x, y, device)
    print('| Distance d | Devices | Cases | rms deviation | rms over error, constant | rms over error, 1 + d '
          '| inside 68 %, constant | 1 + d | inside 95 %, constant | 1 + d |')
    print('|' + '---|'*10)
    for low, high in BINS + [(0, 4)]:
        part = [c for c in cases if low < c[2] <= high]
        e, d = (np.array([c[k] for c in part]) for k in (1, 2))
        plain, wide = abs(e)/SIGMA, abs(e)/(SIGMA*(1 + d))
        name = 'inside' if high == 0 else 'all outside' if (low, high) == (0, 4) else '%g to %g' % (low, high)
        print('| %s | %d | %d | %.2f | %.2f | %.2f |' % (name, len({c[0] for c in part}), len(part),
              (e**2).mean()**0.5, (plain**2).mean()**0.5, (wide**2).mean()**0.5)
              + ''.join(' %.0f %% |' % (100*(z < k).mean()) for k in (0.994, 1.96) for z in (plain, wide)))
    outside = [c for c in cases if c[2] > 0]
    print('\n| Error s (1 + g d) fitted to | s | g | 95 % of s | 95 % of g | draws with g = 0 |\n|---|---|---|---|---|---|')
    for name, part, constants in (('cases outside, s = 0.2', outside, (SIGMA,)),
                                  ('cases outside', outside, np.linspace(0.08, 0.5, 43)),
                                  ('all cases', cases, np.linspace(0.08, 0.5, 43))):
        devices = sorted({c[0] for c in part})
        random = np.random.default_rng(1)
        drawn = np.array([growth(part, random.choice(devices, len(devices)), constants) for _ in range(1000)])
        low, high = np.percentile(drawn, [2.5, 97.5], axis=0)
        print('| %s | %.2f | %.2f | %.2f to %.2f | %.2f to %.2f | %.1f %% |'
              % (name, *growth(part, devices, constants), low[0], high[0], low[1], high[1], 100*(drawn[:, 1] == 0).mean()))


main()
