"""Largest density of W7-X plasmas against the collapses of Fuchert 2020.

python3 w7x_collapses.py DENSITY_LIMIT ../../examples/density-limit/w7x-size.nml w7x_collapses.csv > w7x_limits.csv
The last file comes from extract_fuchert.py. Standard configuration of the paper: R = 5.5 m, a = 0.51 m, 2.41 T.
Impurity fractions are those of the paper for its Z_eff: below 2 with boron on the wall, 4 as an example without.
"""
import csv
import math
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

POWERS = (0.5, 1, 2, 3, 5)
SHAPES = {'1-0.8rho^2': '5e19, -4e19', '1-0.8rho^6': '5e19, 0, 0, -4e19'}
CASES = [(wall, element, fraction, residence, shape)
         for wall, pairs in (('boronized', (('O', 0.018), ('C', 0.033))), ('unboronized', (('O', 0.054), ('C', 0.10))))
         for element, fraction in pairs for residence in (0, 0.01) for shape in SHAPES]


def limit(program, deck, power, element, fraction, residence, shape):
    for key, value in (('minor', 0.51), ('field', 2.41), ('density', SHAPES[shape]), ('power_e', power*1e6),
                       ('impurity', f"'{element}'"), ('impurity_fraction', f'{fraction}, impurity_residence = {residence}')):
        pattern = rf'(?<![\w%]){key}\s*=\s*' + (r'[^\n]+' if key == 'density' else r'[^,\n]+')
        deck, count = re.subn(pattern, f'{key} = {value}', deck)
        assert count == 1, key
    with tempfile.NamedTemporaryFile('w', suffix='.nml') as file:
        file.write(deck)
        file.flush()
        done = subprocess.run([program, file.name], capture_output=True, text=True)
    found = re.search(r'average over rho \[m\^-3\]\s+(\S+)\s+(\S+)', done.stdout)
    first = re.search(r'colder edge before \[m\^-3\]\s+(\S+)', done.stdout)
    if not found:
        print(done.stderr, file=sys.stderr)
        return math.nan, math.nan, math.nan
    return float(found[1])/1e19, float(found[2]), float(first[1])/1e19 if first else float(found[1])/1e19


def power_law(points):
    """n at 1 MW, exponent, its standard error and the scatter of ln n"""
    x, y = [math.log(p) for p, _ in points], [math.log(n) for _, n in points]
    m, mx, my = len(x), sum(x)/len(x), sum(y)/len(y)
    sxx = sum((u - mx)**2 for u in x)
    b = sum((u - mx)*(v - my) for u, v in zip(x, y))/sxx
    s = math.sqrt(sum((v - my - b*(u - mx))**2 for u, v in zip(x, y))/max(1, m - 2))
    return math.exp(my - b*mx), b, s/math.sqrt(sxx), s


def main():
    program, deck = sys.argv[1], open(sys.argv[2]).read()
    print('wall,element,fraction,residence_s,shape,power_MW,limit_1e19_m-3,numerical_error,first_jump_1e19_m-3')
    for wall, figure in (('boronized', 'fig3'), ('unboronized', 'fig2')):
        with open(sys.argv[3]) as file:
            rows = [r for r in csv.reader(file) if r[0] == figure]
        n, b, error, scatter = power_law([(float(r[2]), float(r[3])) for r in rows])
        print(f'# {wall}, measured: {len(rows)} collapses, {n:.2f} P^({b:.2f} +- {error:.2f}), scatter {scatter:.2f}')
        for case in (c for c in CASES if c[0] == wall):
            with ThreadPoolExecutor() as pool:
                runs = list(pool.map(lambda power: limit(program, deck, power, *case[1:]), POWERS))
            for power, (top, numerical, first) in zip(POWERS, runs):
                print(','.join(str(v) for v in case) + f',{power},{top:.3f},{numerical:.1e},{first:.3f}', flush=True)
            found = [(power, run[0]) for power, run in zip(POWERS, runs)]
            n, b, _, _ = power_law(found)
            print(f'# {" ".join(str(v) for v in case)}: {n:.2f} P^{b:.2f}', flush=True)


if __name__ == '__main__':
    main()
