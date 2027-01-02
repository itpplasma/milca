"""TORAX and profile_evolution from one start with the same critical gradient model.

TORAX, https://github.com/google-deepmind/torax, Apache 2.0, v2.0.0, commit fcd40a62. In an
environment with torax:

    python -I torax_evolution.py run OUT_DIR
    python -I torax_evolution.py compare OUT_DIR PROFILE_EVOLUTION

Circular tokamak of torax_case.py with a held current profile. Temperatures and density start as parabolas
in rho, and 30 MW heat the plasma. In the case density a particle source is on and the density
follows, in the case heat it stays. run does every case with the cells and steps of GRIDS, the finest
last. The critical gradient model of TORAX leaves out the heat that particles carry, and so does
profile_evolution here. compare writes the inputs of profile_evolution and OUT_DIR/torax_evolution.csv, with the change
of both codes on their last refinement.
"""

import pathlib
import subprocess
import sys

import numpy as np

POWER, PARTICLES = 30e6, 2e21  # [W], [1/s]
EDGE, CENTRE = 0.3, 3.0  # temperatures at the start [keV]
DENSITY = (1.0e20, 0.8e20)  # axis, edge [m^-3]
STIFFNESS, SHARE, DIFFUSION = 2.0, 0.5, 0.2
MASS = 2.51505  # mean of D and T as TORAX takes it
TIMES = (0.25, 0.5, 1.0, 2.0, 4.0)  # [s]
GRIDS = [(50, 0.02), (100, 0.01), (200, 0.005)]  # cells, time step [s]
CASES = {"heat": False, "density": True}
RHO = (0.0, 0.2, 0.4, 0.6, 0.8)
QUANTITIES = ("T_e [eV]", "T_i [eV]", "n_e [m^-3]")


def run(out):
    import torax

    rho = np.linspace(0, 1, 801)
    start = EDGE + (CENTRE - EDGE) * (1 - rho**2)
    density = DENSITY[1] + (DENSITY[0] - DENSITY[1]) * (1 - rho**2)
    for name, moving in CASES.items():
        for cells, dt in GRIDS:
            sources = {
                "generic_heat": {"P_total": POWER, "gaussian_width": 0.3, "gaussian_location": 0.0,
                                 "electron_heat_fraction": 0.6},
                "ei_exchange": {},
            }
            if moving:
                sources["generic_particle"] = {"S_total": PARTICLES, "particle_width": 0.4,
                                               "deposition_location": 0.0}
            config = {
                "profile_conditions": {
                    "I_p": 9e6, "psi_source": "j", "T_i_right_bc": EDGE, "T_e_right_bc": EDGE,
                    "T_i": (rho, start), "T_e": (rho, start),
                    "n_e": (rho, density), "n_e_right_bc": DENSITY[1],
                },
                "plasma_composition": {"main_ion": {"D": 0.5, "T": 0.5}, "Z_eff": 1.0},
                "numerics": {"evolve_density": moving},
                "geometry": {"model_name": "circular", "n_rho": cells, "elongation_LCFS": 1.0},
                "sources": sources, "pedestal": {},
                "transport": {
                    "chi_min": 1e-6, "chi_max": 1e4, "D_e_min": 1e-6,
                    "core_transport_models": {"cgm": {
                        "model_name": "cgm", "alpha": 1.0, "chi_stiff": STIFFNESS,
                        "chi_e_i_ratio": 1 / SHARE, "chi_D_ratio": 1 / SHARE / DIFFUSION,
                        "VR_D_ratio": 0.0}},
                },
                "solver": {"solver_type": "newton_raphson"},
                "time_step_calculator": {"calculator_type": "fixed", "dt": dt, "t_final": TIMES[-1]},
            }
            tree = torax.run_simulation(torax.ToraxConfig.from_dict(config)).simulation_output_to_xr()
            np.savez(out / f"{name}-{cells}.npz",
                     **{k: v.values for k, v in tree["profiles"].data_vars.items()},
                     **{"s_" + k: v.values for k, v in tree["scalars"].data_vars.items()},
                     **{k: v.values for k, v in tree.coords.items()})
            print(name, cells, len(tree.coords["time"]), flush=True)


def milca(out, program, name, z, cells, dt, time):
    """rho and T_e, T_i, n_e there at the time, seconds of the run."""
    rho, face = z["rho_cell_norm"], z["rho_face_norm"]
    at = lambda key: z[key][-1, 1:-1]
    slope = at("vpr")
    density = DENSITY[1] + (DENSITY[0] - DENSITY[1]) * (1 - rho**2)
    births = z["s_generic_particle"][-1] if CASES[name] else 0 * rho
    np.savetxt(out / f"evolution-{name}.txt", np.column_stack([
        rho, slope, at("g1") / slope**2, at("r_mid"), np.interp(rho, face, z["q"][-1]), density,
        z["p_generic_heat_e"][-1], z["p_generic_heat_i"][-1], 0 * rho, births]), fmt="%.10e",
        header="rho dV/drho grad2 r q n_e p_e p_i radiation particles")
    edge = 1e3 * EDGE
    settings = {
        "table": f"'evolution-{name}.txt'", "major": z["s_R_major"][-1], "field": z["s_B_0"][-1], "cells": cells,
        "density": f"{DENSITY[0]}, {DENSITY[1] - DENSITY[0]}", "solve_density": "FT"[CASES[name]],
        "edge_te": edge, "edge_ti": edge, "model%mass": MASS, "model%convection": 0, "model%q_exponent": 0,
        "model%stiffness_i": STIFFNESS, "model%electron_share": SHARE, "model%diffusion_ratio": DIFFUSION,
        "model%residual_i": 0, "model%residual_e": 0, "model%stiffness_e": 0, "model%axisymmetric": 0,
        "model%width": 1e-3, "model%bremsstrahlung": 0,
    }
    steps = 2 * max(1, round(time / dt / 2))
    text = "&profiles" + "".join(f"\n  {k} = {v}" for k, v in settings.items()) + "\n/\n"
    text += (f"&evolution\n  duration = {time}, steps = {steps}, outputs = 1\n"
             f"  start_te = {1e3 * CENTRE}, start_ti = {1e3 * CENTRE}\n/\n")
    (out / f"evolution-{name}.nml").write_text(text)
    result = subprocess.run([program, f"evolution-{name}.nml"], cwd=out, capture_output=True, text=True,
                            check=True).stdout
    lines = result.split("\n\n")[1].splitlines()[1:]
    table = np.array([[float(x) for x in line.split()] for line in lines])
    return table[:, 0], table[:, 1:4], float(result.split("\ntime ")[1].split()[0])


def compare(out, program):
    program = str(pathlib.Path(program).resolve())
    lines = ["case,time_s,quantity,rho,milca,torax,difference_percent,change_milca_percent,"
             "change_torax_percent"]
    largest = {}
    for name in CASES:
        for time in TIMES:
            own, other = [], []
            for cells, dt in GRIDS[-2:]:
                z = np.load(out / f"{name}-{cells}.npz")
                rho, values, _ = milca(out, program, name, z, cells, dt, time)
                own.append([np.interp(RHO, rho, values[:, i]) for i in range(3)])
                k = int(np.argmin(np.abs(z["time"] - time)))
                assert abs(z["time"][k] - time) < 1e-9
                # The nodes of the output of MILCA, between which both are taken as linear
                other.append([np.interp(RHO, rho, np.interp(rho, z["rho_norm"], z[key][k] * unit))
                              for key, unit in (("T_e", 1e3), ("T_i", 1e3), ("n_e", 1))])
            for i, quantity in enumerate(QUANTITIES):
                for j, x in enumerate(RHO):
                    a, b = own[1][i][j], other[1][i][j]
                    row = [a / b - 1, own[1][i][j] / own[0][i][j] - 1, other[1][i][j] / other[0][i][j] - 1]
                    lines.append(f"{name},{time},{quantity},{x},{a:.6g},{b:.6g},"
                                 + ",".join(f"{100 * r:.3f}" for r in row))
                    key = (name, quantity)
                    largest[key] = np.maximum(largest.get(key, 0), np.abs(row))
    (out / "torax_evolution.csv").write_text("\n".join(lines) + "\n")
    print("largest difference, change of MILCA, change of TORAX [%]")
    for key, row in largest.items():
        print(*key, *(f"{100 * r:.3f}" for r in row))


if __name__ == "__main__":
    {"run": run, "compare": lambda out: compare(out, sys.argv[3])}[sys.argv[1]](pathlib.Path(sys.argv[2]))
