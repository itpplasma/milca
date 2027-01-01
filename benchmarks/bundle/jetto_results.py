"""Results in an IMAS file in the format of milca_bundle, for milca_bundle compare.

python -I jetto_results.py FILE.nc RUN DIRECTORY, with RUN the directory of milca_bundle run for this file.
Needs netCDF4.
"""
import pathlib
import shutil
import sys

import netCDF4
import numpy as np

source, run, out = (pathlib.Path(a).resolve() for a in sys.argv[1:4])
with netCDF4.Dataset(source) as file:
    profiles, equilibrium = file["core_profiles/0"], file["equilibrium/0"]
    rho = np.ravel(profiles["profiles_1d.grid.rho_tor_norm"][0])
    current = np.ravel(profiles["profiles_1d.j_bootstrap"][0])  # <j.B>/B0
    field = np.ravel(profiles["vacuum_toroidal_field.b0"][0])[0]
    volume = np.ravel(equilibrium["time_slice.profiles_1d.volume"][0])
    flux = np.ravel(equilibrium["time_slice.profiles_1d.psi"][0])
values = [("account", "", "volume", "m^3", np.interp(0.99, (flux - flux[0])/(flux[-1] - flux[0]), volume))]
values += [("neoclassical_surfaces", f"rho = {r:.2f}", "bootstrap current <j.B>", "T A/m^2",
            np.interp(r, rho, current)*field) for r in (0.3, 0.5, 0.7)]
out.mkdir(parents=True, exist_ok=True)
shutil.copytree(run/"input", out/"input", dirs_exist_ok=True)
with open(out/"results.nml", "w") as file:
    print("&run\n  version = 1\n  code = 'JETTO'\n/", file=file)
    for model, item, quantity, unit, value in values:
        print(f"&result\n  model = '{model}' item = '{item}' name = '{quantity}' unit = '{unit}'\n"
              f"  value = {value:.16e}\n/", file=file)
