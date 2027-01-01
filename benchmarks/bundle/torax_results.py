"""Results of TORAX for a plasma bundle in the format of milca_bundle, for milca_bundle compare.

python -I torax_results.py RUN DIRECTORY, with RUN a directory of milca_bundle run whose input is a G-EQDSK
file with deuterium and tritium of equal temperature. Needs torax 2.0.0.
"""
import pathlib
import re
import shutil
import sys

import numpy as np
import torax

run, out = (pathlib.Path(a).resolve() for a in sys.argv[1:3])
LAST = 0.99  # poloidal flux at the last surface, as in milca_bundle run


def groups(text, name):
    """Variables of each group of this name"""
    found = re.findall(rf"^&{name}\n(.*?)^/", text, re.S | re.M)
    return [{k: v.split() for k, v in re.findall(r"^  (\w+) =(.*?)(?=^  \w+ =|\Z)", b, re.S | re.M)}
            for b in found]


def numbers(values):
    return np.array([float(v) for v in values])


def edge_radius(path):
    """Root of the toroidal flux inside of LAST over the whole, from the safety factor in the file"""
    lines = path.read_text().splitlines()
    nr, nz = map(int, lines[0].split()[-2:])
    values, k = [], 1
    while len(values) < 20 + 5*nr + nr*nz:
        values += [float(lines[k][i:i + 16]) for i in range(0, len(lines[k].rstrip()), 16)]
        k += 1
    q = np.abs(values[-nr:])
    x = np.linspace(0, 1, nr)
    flux = np.concatenate([[0], np.cumsum((q[1:] + q[:-1])/2)])
    return np.sqrt(np.interp(LAST, x, flux)/flux[-1])


text = (run/"input/bundle.nml").read_text()
equilibrium, profiles, ions = groups(text, "equilibrium")[0], groups(text, "profiles")[0], groups(text, "ion")
name = equilibrium["file"][0].strip("'")
rho, density = numbers(profiles["rho"]), numbers(profiles["density"])
edge = edge_radius(run/"input"/name)


def profile(y, scale=1.0):
    """Over the radius of TORAX, which ends at the last surface"""
    grid = np.linspace(0, 1, 201)
    return {0.0: {float(x): float(v) for x, v in zip(grid, np.interp(edge*grid, rho, y)*scale)}}


label = {(1, 2): "D", (1, 3): "T", (2, 4): "He4", (4, 9): "Be", (6, 12): "C", (10, 20): "Ne", (18, 40): "Ar",
         (54, 131): "Xe"}
main, ratio = {}, {}
for ion in ions:
    key = label[round(float(ion["z"][0])), round(float(ion["a"][0]))]
    if key in "DT":
        main[key] = float(np.trapezoid(rho*numbers(ion["density"]), rho))
    else:
        ratio[key] = profile(numbers(ion["density"])/density)
main = {k: v/sum(main.values()) for k, v in main.items()}


def with_limiter(path, target):
    """TORAX 2.0.0 refuses a G-EQDSK file without limiter. It gets the boundary once more, which it does not use"""
    lines = path.read_text().splitlines()
    k = max(i for i, line in enumerate(lines) if len(line.split()) == 2 and "." not in line)
    points, limiter = map(int, lines[k].split())
    if limiter == 0:
        end = k + 1 + -(-2*points//5)
        lines = lines[:k] + [f"{points:5d}{points:5d}"] + 2*lines[k + 1:end]
    target.write_text("\n".join(lines) + "\n")


def fits_of_radiation(p):
    """Ratio of both integrals over the same profiles: Stott, Plasma Phys. Control. Fusion 47, 1305 (2005), and
    the fit in docs of MILCA, electrons on ions and on electrons apart"""
    n, t, z = (p[k].values for k in ("n_e", "T_e", "Z_eff"))
    z = np.interp(p[p["n_e"].dims[-1]].values, p[p["Z_eff"].dims[-1]].values, z)
    x = t/510.99895
    first = z*(1 + 2*x)*(1 + 2/z*(1 - 1/(1 + x)))
    second = z*(1 + 1.78*x**1.34) + 2.12*x*(1 + 1.1*x + x**2 - 1.25*x**2.5)
    volume = np.interp(p[p["n_e"].dims[-1]].values, p[p["volume"].dims[-1]].values, p["volume"].values)
    weight = n**2*np.sqrt(t)
    return np.trapezoid(weight*first, volume)/np.trapezoid(weight*second, volume)


def solve(cells, surfaces, resolution):
    config = {
        "profile_conditions": {
            "psi_source": "geometry", "I_p_source": "geometry",
            "T_i": profile(numbers(ions[0]["temperature"]), 1e-3), "T_i_right_bc": None,
            "T_e": profile(numbers(profiles["temperature"]), 1e-3), "T_e_right_bc": None,
            "n_e": profile(density), "n_e_right_bc": None},
        "plasma_composition": {"main_ion": main, "impurity": {"impurity_mode": "n_e_ratios",
                                                              "species": ratio}},
        "numerics": {"evolve_ion_heat": False,
                     "evolve_electron_heat": False, "evolve_density": False, "evolve_current": False},
        "geometry": {"model_name": "eqdsk", "geometry_directory": str(out), "geometry_file": "torax.eqdsk",
                     "cocos": int(equilibrium["cocos"][0]), "last_surface_factor": LAST, "n_rho": cells,
                     "n_surfaces": surfaces, "target_psi_grid_resolution": resolution,
                     "trapped_fraction_source": "exact"},
        "neoclassical": {"bootstrap_current": {"model_name": "redl"}},
        "sources": {"fusion": {}, "bremsstrahlung": {"use_relativistic_correction": True}},
        "pedestal": {}, "transport": {"core_transport_models": {"prescribed": {"model_name": "prescribed"}}},
        "solver": {"solver_type": "linear"}, "time_step_calculator": {"calculator_type": "fixed", "dt": 1e-3, "min_dt": 1e-6, "t_final": 1e-3}}
    history = torax.run_simulation(torax.ToraxConfig.from_dict(config), progress_bar=False)
    data = history.simulation_output_to_xr() if hasattr(history, "simulation_output_to_xr") else history[0]
    s, p = data["scalars"].isel(time=0), data["profiles"].isel(time=0)
    volume = float(p["volume"].values[-1])
    values = {("account", "", "volume", "m^3"): volume,
              ("account", "", "thermal energy", "MJ"): float(s["W_thermal_total"])*1e-6,
              ("account", "", "bremsstrahlung", "MW"): abs(float(s["P_bremsstrahlung_e"]))*1e-6,
              ("account", "", "mean electron density", "m^-3"): float(s["n_e_volume_avg"]),
              ("account", "", "fusion power of D-T", "MW"): float(s["P_fusion"])*1e-6}
    print(f"{cells} cells: bremsstrahlung by the fit of TORAX over that by the fit of MILCA "
          f"{fits_of_radiation(p):.5f}")
    current = p["j_parallel_bootstrap"]
    at = current[current.dims[-1]].values
    for r in (0.3, 0.5, 0.7):
        values["neoclassical_surfaces", f"rho = {r:.2f}", "bootstrap current <j.B>", "T A/m^2"] = \
            float(np.interp(r/edge, at, current.values))*float(s["B_0"])
    return values


out.mkdir(parents=True, exist_ok=True)
with_limiter(run/"input"/name, out/"torax.eqdsk")
fine, coarse = solve(200, 200, 512), solve(100, 100, 256)
shutil.copytree(run/"input", out/"input", dirs_exist_ok=True)
with open(out/"results.nml", "w") as file:
    print(f"&run\n  version = 1\n  code = 'TORAX {torax.__version__}'\n/", file=file)
    for (model, item, quantity, unit), value in fine.items():
        # First order in the cells: the remaining error is the change
        change = abs(value - coarse[model, item, quantity, unit])
        # Integrals of the input have no model. The fit of Bosch and Hale is good to 0.25 %
        left_out = {"fusion power of D-T": 0.0025*value, "volume": 0.0, "thermal energy": 0.0,
                    "mean electron density": 0.0}.get(quantity, -1.0)
        print(f"&result\n  model = '{model}' item = '{item}' name = '{quantity}' unit = '{unit}'\n"
              f"  value = {value:.16e}\n  numerical = {change:.4e}\n  model_error = {left_out:.4e}\n/", file=file)
