"""Energy of the least stable free-boundary mode n = 1 of GPEC.jl on the tokamak of pressure_limit.py at pressures
around the limit, and the pressure where it is zero (docs/steady-plasma.md, "Stability of the state").

usage: gpec_limit.py NESTED_EQUILIBRIUM GPEC_PROJECT JULIA WORK [THREADS]

Each current and pressure is solved by nested_equilibrium as in pressure_limit.py. Its surfaces go to GPEC.jl as
i-file. GPEC.jl: https://github.com/OpenFUSIONToolkit/GPEC (MIT). Needs netCDF4, scipy."""
import os
import struct
import subprocess
import sys
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'stellarator-stability'))
import dcon_compare  # noqa: E402

program, project, julia, work = (Path(x).resolve() for x in sys.argv[1:5])
threads = sys.argv[5] if len(sys.argv) > 5 else '8'
# Current [A] and the limit [Pa] of pressure_limit.py
limits = {2e5: 13604.4, 2.6e5: 20621.8, 3.2e5: 28047.8, 3.6e5: 30263.6, 4e5: 40860.5, 4.4e5: 19357.7}
factors = (0.9, 0.97, 1.0, 1.03, 1.1)
environment = os.environ | {'OMP_NUM_THREADS': threads, 'OMP_WAIT_POLICY': 'passive', 'JULIA_NUM_THREADS': threads}


def equilibrium(path, current, pressure):
    path.mkdir(parents=True, exist_ok=True)
    rbc, _, _, zbs = dcon_compare.harmonics(*dcon_compare.edge('tokamak')[:2], 10)
    lines = ['&nested_input', f' mpol = 10, ntor = 0, phiedge = {np.pi*0.33**2*1.6:.15g}']
    lines += [f' rbc(0,{m}) = {rbc[m]:.15g}, zbs(0,{m}) = {zbs[m]:.15g}' for m in range(11)]
    lines += [' iota = 0.8, prescribe_current = T', f' current(1:2) = {2*current}, {-current}',
              f' pressure = {pressure}, {-2*pressure}, {pressure}', ' radial_elements = 16, map_mpol = 14, error_band = F',
              " wout_file = 'wout.nc'"]
    (path/'case.nml').write_text('\n'.join(lines) + '\n/\n')
    with open(path/'log', 'w') as log:
        subprocess.run([program, '--config', 'case.nml'], cwd=path, stdout=log, stderr=log, check=True, env=environment)


def ifile(path, nr=257, nt=256):
    """Surfaces equal in sqrt(s), the axis first, poloidal flux [Wb/rad], R B_phi, pressure [Pa], q"""
    with Dataset(path/'wout.nc') as f:
        m, r, z, g, iota, p = (np.asarray(f[k][:], float) for k in ('xm', 'rmnc', 'zmns', 'bvco', 'iotaf', 'presf'))
        flux = abs(float(f['phi'][-1]))/(2*np.pi)
    s = np.linspace(0, 1, len(r))
    x = np.linspace(0, 1, nr)
    turn = CubicSpline(s, abs(iota))
    psi = flux*turn.antiderivative()(x**2)
    covariant = abs(CubicSpline((s[1:] + s[:-1])/2, g[1:])(x**2))
    theta = 2*np.pi*np.arange(nt + 1)/nt
    mirrored = np.r_[-np.sqrt(s)[:0:-1], np.sqrt(s)]  # a harmonic m is a power series in rho of the parity of m
    def radial(c):
        return np.array([CubicSpline(mirrored, np.r_[(-1)**int(k)*c[:0:-1, i], c[:, i]])(x) for i, k in enumerate(m)]).T
    big, high = radial(r) @ np.cos(np.outer(m, theta)), radial(z) @ np.sin(np.outer(m, theta))
    if high[-1, nt//4] < 0:
        high = -high
    def record(out, data):
        out.write(struct.pack('<i', len(data)) + data + struct.pack('<i', len(data)))
    with open(path/'equilibrium.ifile', 'wb') as out:
        record(out, struct.pack('<ii', nr, nt + 1))
        for y in (psi, covariant, CubicSpline(s, p)(x**2), 1/turn(x**2), big, high):
            record(out, np.asarray(y, '<f8').tobytes())


DECK = """[Run]
verbose = false
[Equilibrium]
eq_filename = "equilibrium.ifile"
eq_type = "ifile"
jac_type = "hamada"
psilow = 1e-4
psihigh = {high}
psi_accuracy = {accuracy}
mtheta = 512
[ForceFreeStates]
vac_flag = true
qlow = 1.02
qhigh = 1e3
nn = 1
delta_mlow = {modes}
delta_mhigh = {modes}
mtheta_vacuum = 512
truncate_at_rational_offset = false
"""

if __name__ == '__main__':
    folders = []
    for current, limit in limits.items():
        for factor in factors:
            path = work/f'{current:.0f}-{factor}'
            if not (path/'wout.nc').exists():
                equilibrium(path, current, factor*limit)
            ifile(path)
            for name, high, accuracy, modes in (('a', 0.9999, 1e-3, 12), ('b', 0.9999, 1e-4, 16), ('c', 0.999, 1e-3, 12)):
                run = path/name
                run.mkdir(exist_ok=True)
                (run/'equilibrium.ifile').write_bytes((path/'equilibrium.ifile').read_bytes())
                (run/'gpec.toml').write_text(DECK.format(high=high, accuracy=accuracy, modes=modes))
                folders.append(run)
    (work/'run.jl').write_text("""using GeneralizedPerturbedEquilibrium, HDF5
for d in ARGS
    try
        GeneralizedPerturbedEquilibrium.main([d])
        h5open(joinpath(d, "gpec.h5")) do f
            e = read(f, "ForceFreeStates/FreeBoundaryStability/eigenmode_energies")
            println("ENERGY ", d, " ", real(e[1]), " ", read(f, "Equilibrium/q_axis"), " ", read(f, "Equilibrium/q_max"))
        end
    catch error
        println("FAILED ", d, " ", first(sprint(showerror, error), 300))
    end
    flush(stdout)
end
""")
    found = subprocess.run([julia, f'--project={project}', work/'run.jl', *folders], stdout=subprocess.PIPE, text=True, env=environment).stdout
    (work/'energies.txt').write_text(found)
    energy = {}
    for line in found.splitlines():
        if line.startswith('FAILED'):
            print(line)
        if line.startswith('ENERGY'):
            _, folder, value, axis, edge = line.split()
            energy[Path(folder).parent.name, Path(folder).name] = float(value), float(axis), float(edge)
    print('current [A], setting, energy of the least stable mode at', factors, 'times the limit, limit of GPEC.jl over that of MILCA, q at the edge')
    for current, limit in limits.items():
        for name in 'abc':
            e = np.array([energy.get((f'{current:.0f}-{x}', name), (np.nan,)*3)[0] for x in factors])
            # The last change from stable to unstable: with q just below an integer at the edge a mode of the
            # edge is unstable at lower pressure as well
            k = np.flatnonzero((e[:-1] > 0) & (e[1:] < 0))[-1:]
            zero = factors[k[0]] + e[k[0]]/(e[k[0]] - e[k[0] + 1])*(factors[k[0] + 1] - factors[k[0]]) if len(k) else np.nan
            print(f'{current:8.0f} {name}', *(f'{x:11.3e}' for x in e), f'{zero:8.4f}', *(f"{energy.get((f'{current:.0f}-{x}', name), (np.nan,)*3)[2]:6.3f}" for x in factors))
