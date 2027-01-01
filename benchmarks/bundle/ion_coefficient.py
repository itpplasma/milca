"""Part of the bootstrap current from the gradient of the ion temperature, for one kind of ions with a charge.

python -I ion_coefficient.py PROGRAMS RUN, with RUN a directory of milca_bundle run that holds wout_nested.nc.
The pressure of the ions is that of the electrons for every charge. 1 minute on 16 cores.

With dn, dT for the two gradients, <j.B> = L (dn p + (1 + alpha) dT p_i): alpha follows from two runs.
"""
import pathlib
import subprocess
import sys

programs, run = (pathlib.Path(a).resolve() for a in sys.argv[1:3])
S, DENSITY, TEMPERATURE, SLOPE = 0.0922, 2.0e20, 1.5e4, -0.5
deck = run/"ion_coefficient.nml"


def current(z, density, ions):
    """<j.B> of drift kinetics and of the formula of Redl for the logarithmic slopes in s at S"""
    def line(value, slope):
        return f"{value*(1 - slope*S):.15e} {value*slope:.15e}"
    deck.write_text(f"""&neoclassical
  equilibrium = 'wout_nested.nc', s = {S}
  density = {line(DENSITY, density)}
  electron_temperature = {line(TEMPERATURE, 0.0)}
  ion_temperature = {line(TEMPERATURE*z, ions)}
  effective_charge = {z}, options%mass = 2.5, options%legendre = 120
  helicity = 0, boozer = 16, 0, options%nzeta = 1, options%ntheta = 37
/
""")
    out = subprocess.run([programs/"neoclassical_surfaces", deck.name], cwd=run, text=True,
                         capture_output=True, check=True).stdout
    row = next(r for r in out.splitlines() if r.strip() and r[0] != "#").split()
    return float(row[1]), float(row[2])


print("charge  alpha of drift kinetics  of the formula")
for charge in (1.0, 1.2, 2.0, 3.0):
    by_density, by_ions = current(charge, SLOPE, 0.0), current(charge, 0.0, SLOPE)
    # The gradient of the density acts on both pressures, that of the ions on one half
    print(f"{charge:4.1f}", *(f"{2*i/n - 1:12.3f}" for n, i in zip(by_density, by_ions)))
deck.unlink()
