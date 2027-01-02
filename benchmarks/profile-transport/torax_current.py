"""TORAX and profile_evolution with the current: ramp of the current under constant heating.

TORAX, https://github.com/google-deepmind/torax, Apache 2.0, v2.0.0, commit fcd40a62. In an environment with
torax, scipy and netCDF4, with the VMEC file of ../current-diffusion/equilibrium.nml:

    python -I torax_current.py run WOUT OUT_DIR CASE        # each of ohmic, bootstrap, aligned
    python -I torax_current.py compare WOUT OUT_DIR PROFILE_EVOLUTION

Deuterium at a given density. 5 MW heat it while the current rises from 1.1 to 2.2 MA in 2 s and then stays. Both
codes use the critical gradient model of torax_evolution.py, conductivity and bootstrap current of Redl et al.
and the ohmic heat. In the case ohmic the bootstrap current is off. In the case aligned it is on and
two parts of TORAX are replaced by what profile_evolution does: the electric field heats by its work on the whole
current and not on the ohmic part only, and the trapped fraction is that of the surfaces of the VMEC file in place
of a formula. compare writes OUT_DIR/torax_current.csv with the change of both codes on their last refinement.
"""

import importlib.util
import pathlib
import re
import subprocess
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("torax_case", HERE.parent / "current-diffusion" / "torax_case.py")
case = importlib.util.module_from_spec(spec)
spec.loader.exec_module(case)

AMPERES = {0.0: 1.1e6, 2.0: 2.2e6, 4.0: 2.2e6}
POWER = 5e6
EDGE, CENTRE = 0.2, 1.5  # temperatures at the start [keV]
DENSITY = (5.0e19, 2.5e19)
STIFFNESS, SHARE = 2.0, 0.5
MASS = 2.0141
TIMES = (1.0, 2.0, 4.0)
GRIDS = [(50, 0.01), (100, 0.005), (200, 0.0025)]
CASES = {"ohmic": False, "bootstrap": True, "aligned": True}
RHO = (0.2, 0.4, 0.6, 0.8)


def trapped(wout):
    """rho and 1 - 3/4 <B^2> int lambda dlambda/<sqrt(1 - lambda B)> on the surfaces of the table"""
    rho, b2, jac = case.surfaces(wout, field=True)
    x, w = np.polynomial.legendre.leggauss(64)
    x, w = (1 + x) / 2, w / 2
    fraction = []
    for field, share in zip(np.sqrt(b2), jac / jac.sum(1, keepdims=True)):
        bounce = (1 - x**2) / field.max()
        passing = (share * np.sqrt(np.maximum(0, 1 - np.outer(bounce, field)))).sum(1)
        fraction.append(1 - 0.75 * (share * field**2).sum() * (w * 2 * x / field.max() * bounce / passing).sum())
    return rho, np.array(fraction)


def run(wout, out, name):
    import torax

    table = case.surfaces(wout)
    rho = np.linspace(0, 1, 801)
    start = EDGE + (CENTRE - EDGE) * (1 - rho**2)
    density = DENSITY[1] + (DENSITY[0] - DENSITY[1]) * (1 - rho**2)
    if name == "aligned":
        align(wout)
    for cells, dt in GRIDS:
        config = {
            "profile_conditions": {
                "I_p": AMPERES, "psi_source": "geometry", "T_i_right_bc": EDGE,
                "T_e_right_bc": EDGE, "T_i": (rho, start), "T_e": (rho, start), "n_e": (rho, density),
                "n_e_right_bc": DENSITY[1],
            },
            "plasma_composition": {"main_ion": "D", "Z_eff": 1.0},
            "numerics": {"evolve_density": False, "evolve_current": True},
            "geometry": {"model_name": "chease", "chease_data": table, "R_major": case.R0, "a_minor": 1.0,
                         "B_0": case.B0, "n_rho": cells},
            "neoclassical": {"conductivity": {"model_name": "redl"},
                             "bootstrap_current": {"model_name": "redl" if CASES[name] else "zeros"}},
            "sources": {
                "generic_heat": {"P_total": POWER, "gaussian_width": 0.4, "gaussian_location": 0.0,
                                 "electron_heat_fraction": 0.6},
                "ei_exchange": {}, "ohmic": {},
            },
            "pedestal": {},
            "transport": {"chi_min": 1e-6, "chi_max": 1e4, "D_e_min": 1e-6, "core_transport_models": {"cgm": {
                "model_name": "cgm", "alpha": 1.0, "chi_stiff": STIFFNESS, "chi_e_i_ratio": 1 / SHARE,
                "chi_D_ratio": 10.0, "VR_D_ratio": 0.0}}},
            # Its Newton iteration cuts the step to 1e-5 s here, and the fixed point without the terms of
            # Pereverzev ends far from the solution
            "solver": {"solver_type": "linear", "use_fixed_point": True, "n_fixed_point_iterations": 50,
                       "use_pereverzev": True},
            "time_step_calculator": {"calculator_type": "fixed", "dt": dt, "t_final": TIMES[-1]},
        }
        tree = torax.run_simulation(torax.ToraxConfig.from_dict(config)).simulation_output_to_xr()
        np.savez(out / f"{name}-{cells}.npz", **{k: v.values for k, v in tree["profiles"].data_vars.items()},
                 **{"s_" + k: v.values for k, v in tree["scalars"].data_vars.items()},
                 **{k: v.values for k, v in tree.coords.items()})
        assert abs(tree.coords["time"].values[-1] - TIMES[-1]) < 1e-9
        print(name, cells, len(tree.coords["time"]), flush=True)


def align(wout):
    from torax._src.geometry import trapped_fraction
    from torax._src.sources import ohmic_heat_source

    rho, fraction = trapped(wout)

    def given(epsilon, delta):
        old = formula(epsilon, delta)
        # The table of TORAX may have the axis in front
        new = np.concatenate([np.zeros(len(epsilon) - len(rho)), fraction])
        print("trapped fraction at rho = 0.5: surfaces", new[len(new) // 2], "formula", float(old[len(new) // 2]))
        return new

    formula = trapped_fraction.calculate_sauter_trapped_fraction
    trapped_fraction.calculate_sauter_trapped_fraction = given
    source = ohmic_heat_source.OhmicHeatSource
    original = source._get_model_value

    def work(self, runtime_params, geo, core_profiles, source_state, *, phi_b_dot):
        # Fixed toroidal flux. V dI per volume, of the formula of TORAX only the type remains
        import dataclasses

        value, state = original(self, runtime_params, geo, core_profiles, source_state, phi_b_dot=phi_b_dot)
        power = core_profiles.psidot.value * core_profiles.poloidal_flux.j_toroidal_total * geo.spr / geo.vpr
        return dataclasses.replace(value, power_density_e=power), state

    source._get_model_value = work


def milca(wout, out, program, name, z, cells, dt):
    """Lines of the output, profiles at the end"""
    rho = z["rho_cell_norm"]
    at = lambda key: z[key][-1, 1:-1]
    slope = at("vpr")
    # The diffusivity of this model of TORAX contains the major radius of each surface, that of MILCA one value
    table = case.surfaces(wout)
    local = np.interp(rho, np.linspace(0, 1, 401)[1:], (table["R_INBOARD"] + table["R_OUTBOARD"]) / 2)
    density = DENSITY[1] + (DENSITY[0] - DENSITY[1]) * (1 - rho**2)
    np.savetxt(out / f"current-{name}.txt", np.column_stack([
        rho, slope, at("g1") / slope**2 / local, at("r_mid"), 1 + 0 * rho, density, z["p_generic_heat_e"][-1],
        z["p_generic_heat_i"][-1], 0 * rho, 0 * rho]), fmt="%.10e",
        header="rho dV/drho grad2 r q n_e p_e p_i radiation particles. The last q is that of the current")
    settings = {
        "table": f"'current-{name}.txt'", "major": case.R0, "field": z["s_B_0"][-1], "cells": cells,
        "density": f"{DENSITY[0]}, {DENSITY[1] - DENSITY[0]}", "edge_te": 1e3 * EDGE, "edge_ti": 1e3 * EDGE,
        "model%mass": MASS, "model%convection": 0, "model%q_exponent": 0, "model%stiffness_i": STIFFNESS,
        "model%electron_share": SHARE, "model%residual_i": 0, "model%residual_e": 0, "model%stiffness_e": 0,
        "model%axisymmetric": 0, "model%width": 1e-3,
        # TORAX takes the absolute value of the shear, which the bootstrap current reverses next to the axis
        "model%limit_reversed": 1, "model%bremsstrahlung": 0,
    }
    times, values = zip(*AMPERES.items())
    steps = round(TIMES[-1] / dt)
    text = "&profiles" + "".join(f"\n  {k} = {v}" for k, v in settings.items()) + "\n/\n"
    text += (f"&evolution\n  duration = {TIMES[-1]}, steps = {steps}, outputs = 4, time = {str(times)[1:-1]}\n"
             f"  start_te = {1e3 * CENTRE}, start_ti = {1e3 * CENTRE}\n/\n&current\n  equilibrium = '{wout.name}'\n"
             f"  amperes = {str(values)[1:-1]}, bootstrap = {'FT'[CASES[name]]}\n/\n")
    (out / f"current-{name}.nml").write_text(text)
    result = subprocess.run([program, f"current-{name}.nml"], cwd=out, capture_output=True, text=True,
                            check=True).stdout
    block = result.split("\n\n")
    rows = np.array([[float(x) for x in line.split()] for line in block[0].splitlines()[1:]])
    profile = np.array([[float(x) for x in line.split()] for line in block[1].splitlines()[1:]])
    return rows, profile, float(re.search(r"^time +(\S+)", result, re.M).group(1))


def compare(wout, out, program):
    program = str(pathlib.Path(program).resolve())
    lines = ["case,time_s,quantity,rho,milca,torax,difference_percent,change_milca_percent,change_torax_percent"]
    scalar = {"bootstrap current [A]": (10, "s_I_bootstrap"), "loop voltage [V]": (12, "s_v_loop_lcfs"),
              "ohmic heat [W]": (13, "s_P_ohmic_e"), "li(3)": (15, "s_li3"), "current [A]": (9, "I_p_profile")}
    for name in CASES:
        own, other = [], []
        for cells, dt in GRIDS[-2:]:
            z = np.load(out / f"{name}-{cells}.npz")
            rows, profile, seconds = milca(wout, out, program, name, z, cells, dt)
            print(name, cells, "cells", seconds, "s")
            mine, theirs = {}, {}
            for t in TIMES:
                row = rows[np.argmin(np.abs(rows[:, 0] - t))]
                k = int(np.argmin(np.abs(z["time"] - t)))
                assert abs(z["time"][k] - t) < 1e-9
                for quantity, (column, key) in scalar.items():
                    if "bootstrap" in quantity and not CASES[name]:
                        continue
                    mine[t, quantity, ""], theirs[t, quantity, ""] = row[column], abs(np.ravel(z[key][k])[-1])
                mine[t, "T_e [eV]", 0], theirs[t, "T_e [eV]", 0] = row[1], 1e3 * z["T_e"][k, 0]
                mine[t, "T_i [eV]", 0], theirs[t, "T_i [eV]", 0] = row[2], 1e3 * z["T_i"][k, 0]
            for x in RHO:
                for column, key in ((1, "T_e"), (2, "T_i")):
                    mine[TIMES[-1], key + " [eV]", x] = np.interp(x, profile[:, 0], profile[:, column])
                    theirs[TIMES[-1], key + " [eV]", x] = 1e3 * np.interp(x, z["rho_norm"], z[key][-1])
            own.append(mine); other.append(theirs)
        for key in own[1]:
            a, b = own[1][key], other[1][key]
            row = [a / b - 1, a / own[0][key] - 1, b / other[0][key] - 1]
            lines.append(f"{name},{key[0]},{key[1]},{key[2]},{a:.6g},{b:.6g}," + ",".join(f"{100 * r:.3f}" for r in row))
    (out / "torax_current.csv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    wout, out = (pathlib.Path(x).resolve() for x in sys.argv[2:4])
    run(wout, out, sys.argv[4]) if sys.argv[1] == "run" else compare(wout, out, sys.argv[4])
