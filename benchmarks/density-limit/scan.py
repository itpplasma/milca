"""Largest density of examples/density-limit/w7x-size.nml with one input changed at a time.

python3 scan.py DENSITY_LIMIT ../../examples/density-limit/w7x-size.nml > scan.csv
DENSITY_LIMIT: the program of MILCA. About 1 s per line.
"""
import os
import re
import subprocess
import sys
import tempfile

cases = ['power_e=5e6'] + [f'power_e={p}e6' for p in (1, 2, 10)] \
    + [f'impurity_fraction={f}' for f in (0.0025, 0.04)] \
    + [f'edge_te={t}' for t in (5, 10, 20, 35, 70, 100, 200)] \
    + [f'width_e={w}' for w in (0.15, 0.6)] + ["impurity='C'", 'model%chi_e=0.35', 'model%chi_e=1.4'] \
    + ['cells=100', 'cells=400']
columns = {
    'limit_m-3': r'average over rho \[m\^-3\]\s+(\S+)',
    'numerical_error': r'average over rho \[m\^-3\]\s+\S+\s+(\S+)',
    'first_jump_m-3': r'colder edge before \[m\^-3\]\s+(\S+)',
    'no_heat_to_edge_m-3': r'reaches the edge \[m\^-3\]\s+(\S+)',
    'te0_eV': r'above it \[eV\]\s+(\S+)',
    'te0_after_eV': r'above it \[eV\]\s+\S+\s+(\S+)',
    'radiated_part': r'its part of the heating\s+(\S+)',
    'exponent_heating': r'electron heating\s+(\S+)',
    'exponent_impurity': r'\nimpurity\s+(\S+)',
    'exponent_edge_te': r'edge T_e\s+(\S+)',
    'exponent_chi': r'prescribed diffusivity\s+(\S+)',
}


def run(program, deck, case):
    name, value = case.split('=')
    for key in (name, 'edge_ti') if name == 'edge_te' else (name,):
        deck, count = re.subn(rf'(?<![\w%]){re.escape(key)}\s*=\s*[^,\n]+', f'{key} = {value}', deck)
        assert count == 1, key
    with tempfile.NamedTemporaryFile('w', suffix='.nml', delete=False) as file:
        file.write(deck)
    out = subprocess.run([program, file.name], capture_output=True, text=True, check=True).stdout
    os.remove(file.name)
    found = [re.search(pattern, out) for pattern in columns.values()]
    return [m.group(1) if m else '' for m in found]


if __name__ == '__main__':
    with open(sys.argv[2]) as file:
        text = file.read()
    print('changed,' + ','.join(columns))
    for case in cases:
        print(case + ',' + ','.join(run(sys.argv[1], text, case)), flush=True)
