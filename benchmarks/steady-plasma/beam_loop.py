"""Steady plasma and its neutral beam together (docs/steady-plasma.md, "Beams"): nested_equilibrium and
neutral_beam in turn until density, temperature, equilibrium and fast ions belong to each other.

usage: beam_loop.py NESTED_EQUILIBRIUM NEUTRAL_BEAM WORK [THREADS [SHELLS [CASE]]]

tokamak (default): examples/steady-plasma/beam.nml, beam-profiles.nml and beam-injection.nml.
stellarator: the quasi-axisymmetric one of fast_ions.py with 50 MW and 10 MW of deuterium at 500 keV
more, tangent to R = 9.5 m. Each pass gives
neutral_beam n_e and T_e of the last state at 51 equidistant rho. Needs netCDF4."""
import os
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset

nested, beam, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3])
threads, shells, name = (sys.argv[4:] + ['8', '20', 'tokamak'][len(sys.argv) - 4:])[:3]
source = Path(__file__).resolve().parents[2]/'examples/steady-plasma'
work.mkdir(parents=True, exist_ok=True)
plain = (source/'beam.nml').read_text()
profiles = (source/'beam-profiles.nml').read_text()
injection = (source/'beam-injection.nml').read_text()
if name == 'stellarator':
    plain = (source.parent/'nested-equilibrium/precise-qa-bootstrap.nml').read_text()
    for key in ('density', 'electron_temperature', 'ion_temperature', 'effective_charge', 'wout_file'):
        plain = re.sub(rf'^\s*{key}\b.*\n', '', plain, flags=re.M)
    plain = plain[:plain.rindex('/')] + "  transport_file = 'beam-profiles.nml', wout_file = 'wout_beam.nc', error_band = F\n" \
        "! fast_ion_files = 'beam-fast.csv'\n/\n"
    profiles = ('&profiles\n edge = 0.9\n density = 1e20, -0.5e20\n power_e = 30e6, power_i = 20e6\n'
                ' edge_te = 1500, edge_ti = 1500\n model%ripple = 1e-5, model%harmonic = 1\n/\n')
    injection = ("&injection\n equilibrium = 'wout_beam.nc'\n energy = 500, mass = 2, power = 10\n launcher = 15.0, 0.0, 0.0,"
                 ' toroidal_angle = 39.3, radius = 0.15, focus = 5\n density = 1\n temperature = 1\n'
                 " zeff = 1.0, impurity = 6, ion_mass = 2\n profiles_file = 'beam-fast.csv'\n/\n")
(work/'beam-profiles.nml').write_text(profiles)
(work/'plain.nml').write_text(plain)
(work/'heated.nml').write_text(plain.replace('! fast_ion_files', '  fast_ion_files'))


def run(*command):
    return subprocess.run(command, cwd=work, check=True, capture_output=True, text=True,
                          env=os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive'}).stdout


def state():
    with Dataset(work/'output/nested_equilibrium.nc') as f:
        get = lambda name: np.asarray(f[name][...]).ravel()
        one = lambda name: float(get(name)[0]) if name in f.variables else 0.0
        rho, grid = np.sqrt(get('profile_s')), np.linspace(0, 1, 51)
        return (np.interp(grid, rho, get('electron_density')), np.interp(grid, rho, get('electron_temperature')),
                [one('transport_te_axis'), one('transport_ti_axis'), one('transport_stored'), one('fast_energy'),
                 one('bootstrap_current'), one('fast_current'), one('loop_voltage'), one('raxis_cc')])


run(nested, '--config', 'plain.nml')
density, temperature, values = state()
print('pass  T_e(0) [eV]  T_i(0) [eV]  W [kJ]  W_fast [kJ]  of the beam  I_bs [kA]  I_fast [kA]  of the beam  V_L [V]  R_axis [m]')
for step in range(12):
    if step > 0:
        text = re.sub(r'density = .*', 'density = ' + ', '.join(f'{x:.9e}' for x in density), injection)
        text = re.sub(r'temperature = .*', 'temperature = ' + ', '.join(f'{x:.9e}' for x in temperature), text)
        (work/'beam-injection.nml').write_text(text.replace('profiles_file', f'shells = {shells}, profiles_file'))
        output = run(beam, 'beam-injection.nml')
        driven = float(re.search(r'driven current kA *(\S+)', output)[1])
        energy = float(re.search(r'their energy   MJ *(\S+)', output)[1])*1e3
        run(nested, '--config', 'heated.nml')
        before = values
        density, temperature, values = state()
    else:
        driven = energy = 0.0
    v = values
    print(f'{step:4d} {v[0]:12.2f} {v[1]:12.2f} {v[2]/1e3:7.2f} {v[3]/1e3:12.3f} {energy:12.3f} {v[4]/1e3:10.3f} {v[5]/1e3:12.3f}'
          f' {driven:12.3f} {v[6]:8.5f} {v[7]:11.6f}', flush=True)
    if step > 1 and all(abs(np.subtract(values, before)) <= 1e-4*np.abs(before)):
        break

# dI/ds + mu0 p'/<B^2> I = 2 pi psi' <j.B>/<B^2>: with the current across the field that closes j.B, the
# enclosed current is larger than that of neutral_beam by exp(mu0 (p - p_edge)/<B^2>), here with one <B^2>
table = np.loadtxt(work/'beam-fast.csv', delimiter=',', skiprows=8)
with Dataset(work/'wout_beam.nc') as f:
    pressure = np.asarray(f['presf'][:])
with Dataset(work/'output/nested_equilibrium.nc') as f:  # energy = int (B^2/2 - mu0 p) dV
    square = 2*float(f['energy'][...])/(1 - float(f['betatotal'][...]))/float(f['volume_p'][...])
s = ((table[:, 0] + table[:, 1])/2)**2
factor = np.exp(4e-7*np.pi*(np.interp(s, np.linspace(0, 1, len(pressure)), pressure) - pressure[-1])/square)
weight = table[:, 11]*table[:, 2]
print(f'I_fast over that of the beam {values[5]/1e3/driven:.5f}, expected {np.sum(weight*factor)/np.sum(weight):.5f}')
