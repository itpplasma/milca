"""Steady plasmas with anisotropic fast ions against the isotropic pressures that could replace them
(docs/steady-plasma.md, "When an isotropic pressure is enough").

usage: fast_ions.py NESTED_EQUILIBRIUM WORK [THREADS]

Every case runs without beam ions, with p_par and p_perp, and with an isotropic pressure of the value
(p_par + p_perp)/2 or (p_par + 2 p_perp)/3 in place of both. Printed is the displacement of the
magnetic axis by the beam ions and what the isotropic pressures make of it. Alpha particles are in
all of them. Needs netCDF4."""
import os
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

program, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
threads = sys.argv[3] if len(sys.argv) > 3 else '8'
root = Path(__file__).resolve().parents[2]
rho = np.linspace(0.05, 1, 20)
numbers = lambda a: ', '.join(f'{x:.6g}' for x in a)


def deck(name):
    """Input and transport file without beam ions, field [T] at B_c, axis beam pressure [Pa]"""
    if name == 'tokamak':
        text = (root/'examples/steady-plasma/iter.nml').read_text()
        profiles = (root/'examples/steady-plasma/iter-profiles.nml').read_text()
        return text.replace('iter-profiles.nml', 'profiles.nml'), profiles, 1e5
    text = (root/'examples/nested-equilibrium/precise-qa-bootstrap.nml').read_text()
    for key in ('density', 'electron_temperature', 'ion_temperature', 'effective_charge'):
        text = re.sub(rf'^\s*{key}\b.*\n', '', text, flags=re.M)
    text = text[:text.rindex('/')] + "  transport_file = 'profiles.nml'\n/\n"
    return text, ('&profiles\n edge = 0.9\n density = 1e20, -0.5e20\n power_e = 30e6, power_i = 20e6\n'
                  ' edge_te = 1500, edge_ti = 1500\n model%ripple = 1e-5, model%harmonic = 1\n/\n'), 5e4


def run(name, label, beam=''):
    text, profiles, _ = deck(name)
    path = work/name/label
    path.mkdir(parents=True, exist_ok=True)
    (path/'profiles.nml').write_text(profiles)
    (path/'case.nml').write_text(text[:text.rindex('/')] + beam + ' error_band = F\n/\n')
    with open(path/'log', 'w') as log:
        subprocess.run([program, '--config', 'case.nml'], cwd=path, stdout=log, stderr=log,
                       env=os.environ | {'OMP_NUM_THREADS': threads}, check=True)
    with Dataset(path/'output/nested_equilibrium.nc') as f:
        return {k: float(f[k][()]) if k in f.variables else np.nan for k in (
            'raxis_cc', 'iotaf_edge', 'iotaf_axis', 'bootstrap_current', 'mirror_margin',
            'firehose_margin', 'fast_missed', 'volume_p', 'wb', 'betatotal', 'flux_surface_error')}


def pressures(parallel, perpendicular):
    return f' fast_rho = {numbers(rho)}\n fast_parallel = {numbers(parallel)}\n' \
           f' fast_perpendicular = {numbers(perpendicular)}\n'


for name in ('tokamak', 'stellarator'):
    plain = run(name, 'none')
    field = np.sqrt(2*plain['wb']*4*np.pi**2/plain['volume_p'])
    sum_ = 2*deck(name)[2]*(1 - rho**2)**2  # p_par + p_perp
    print(f"{name}: B = {field:.3f} T, axis {plain['raxis_cc']:.5f} m without beam ions")
    print('T_perp/T_par  B_c/B   shift [mm]  (p_par+p_perp)/2  (p_par+2p_perp)/3  '
          'd iota_edge, its error  mirror  fit')
    # The sum of the pressures is that of every case, so one isotropic run serves all of them
    half = run(name, 'half', pressures(sum_/2, sum_/2))
    for ratio in (0.25, 0.5, 2.0, 4.0, 8.0):
        parallel, perpendicular = sum_/(1 + ratio), sum_*ratio/(1 + ratio)
        mean = run(name, f'mean-{ratio}', pressures((parallel + 2*perpendicular)/3, (parallel + 2*perpendicular)/3))
        for critical in (0.7, 1.0):
            full = run(name, f'full-{ratio}-{critical}', pressures(parallel, perpendicular) +
                       f' hot_anisotropy = {ratio}, hot_critical_field = {critical*field:.5f}\n')
            shift = [1e3*(r['raxis_cc'] - plain['raxis_cc']) for r in (full, half, mean)]
            print(f"{ratio:8.2f} {critical:10.2f} {shift[0]:11.2f} {shift[1]:13.2f} {shift[2]:17.2f}"
                  f" {full['iotaf_edge'] - plain['iotaf_edge']:15.5f} {half['iotaf_edge'] - full['iotaf_edge']:9.5f}"
                  f" {full['mirror_margin']:9.3f} {full['fast_missed']:9.1e}", flush=True)
