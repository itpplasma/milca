"""TORAX and profile_transport on one circular tokamak with the same critical gradient model.

TORAX, https://github.com/google-deepmind/torax, Apache 2.0, v2.0.0, commit fcd40a62. Run it in
an environment with TORAX, in an empty directory:

    uv run --no-project --with TORAX_CHECKOUT python -I torax_case.py run OUT_DIR
    uv run --no-project --with numpy python -I torax_case.py compare OUT_DIR PROFILE_TRANSPORT

run writes for every case the steady state of TORAX, its geometry, density and sources as the
table of profile_transport. compare solves the same table and prints the ratios of the
temperatures.
"""

import pathlib
import subprocess
import sys

import numpy as np

CASES = {
    # Heating [W], temperature at the edge [keV], alpha heating and bremsstrahlung
    "heated": (30e6, 0.3, False),
    "burning": (50e6, 3.0, True),
}
STIFFNESS, SHARE, FUEL_MASS = 2.0, 0.5, 2.5
CELLS = 100


def run(out):
    import torax

    for name, (power, edge, burning) in CASES.items():
        sources = {
            "generic_heat": {"P_total": power, "gaussian_width": 0.3, "gaussian_location": 0.0,
                             "electron_heat_fraction": 0.6},
            "ei_exchange": {},
        }
        if burning:
            sources |= {"fusion": {}, "bremsstrahlung": {}}
        config = {
            "profile_conditions": {
                "I_p": 9e6, "psi_source": "j",
                "T_i_right_bc": edge, "T_e_right_bc": edge,
                "T_i": {0.0: 6.0, 1.0: edge}, "T_e": {0.0: 6.0, 1.0: edge},
                "n_e": {0.0: 1.0e20, 1.0: 0.8e20}, "n_e_right_bc": 0.8e20,
            },
            "plasma_composition": {"main_ion": {"D": 0.5, "T": 0.5}, "Z_eff": 1.0},
            "numerics": {},
            "geometry": {"model_name": "circular", "n_rho": CELLS, "elongation_LCFS": 1.0},
            "sources": sources,
            "pedestal": {},
            "transport": {
                "chi_min": 1e-6, "chi_max": 1e4,
                "core_transport_models": {"cgm": {
                    "model_name": "cgm", "alpha": 1.0, "chi_stiff": STIFFNESS,
                    "chi_e_i_ratio": 1 / SHARE}},
            },
            "solver": {"solver_type": "newton_raphson"},
            "time_step_calculator": {"calculator_type": "fixed", "dt": 1.0, "t_final": 80.0},
        }
        history = torax.run_simulation(torax.ToraxConfig.from_dict(config))
        tree = history.simulation_output_to_xr()
        np.savez(out / f"{name}.npz", **{k: v.values for k, v in tree["profiles"].data_vars.items()},
                 **{"s_" + k: v.values for k, v in tree["scalars"].data_vars.items()},
                 **{k: v.values for k, v in tree.coords.items()})


def solve(program, out, name, columns, settings):
    """Profiles of profile_transport on a table, with the text of its output."""
    np.savetxt(out / f"{name}.txt", np.column_stack(columns), fmt="%.10e",
               header="rho dV/drho grad2 r q n_e p_e p_i radiation particles")
    text = f"&profiles table = '{name}.txt'" + "".join(f"\n  {k} = {v}" for k, v in settings.items())
    (out / f"{name}.nml").write_text(text + "\n/\n")
    text = subprocess.run([program, f"{name}.nml"], cwd=out, capture_output=True, text=True, check=True)
    lines = text.stdout.split("\n\n")[0].splitlines()[1:]
    return np.array([[float(x) for x in line.split()] for line in lines]), text.stdout


def compare(out, program):
    program = str(pathlib.Path(program).resolve())
    print("case     T_e/T_e(TORAX)              T_i/T_i(TORAX)")
    print("         axis    median  range        axis    median  range")
    for name, (power, edge, burning) in CASES.items():
        z = np.load(out / f"{name}.npz")
        rho, face, node = z["rho_cell_norm"], z["rho_face_norm"], z["rho_norm"]
        at = lambda key: z[key][-1, 1:-1]
        slope = at("vpr")
        columns = [rho, slope, at("g1") / slope**2, at("r_mid"), np.interp(rho, face, z["q"][-1]),
                   at("n_e"), z["p_generic_heat_e"][-1], z["p_generic_heat_i"][-1], 0 * rho, 0 * rho]
        settings = {
            "major": z["s_R_major"][-1], "field": z["s_B_0"][-1], "cells": CELLS,
            "edge_te": 1e3 * edge, "edge_ti": 1e3 * edge, "centre": 1.5e4 if burning else 6e3,
            "model%mass": FUEL_MASS, "model%q_exponent": 0, "model%stiffness_i": STIFFNESS,
            "model%electron_share": SHARE, "model%residual_i": 0, "model%residual_e": 0,
            "model%stiffness_e": 0, "model%axisymmetric": 0, "model%width": 1e-3,
            "model%bremsstrahlung": int(burning), "model%fuel": int(burning),
        }
        ours, text = solve(program, out, name, columns, settings)
        ratio = [ours[:, i] / np.interp(ours[:, 0], node, 1e3 * z[key][-1])
                 for i, key in ((1, "T_e"), (2, "T_i"))]
        print(f"{name:8}", "   ".join(f"{r[0]:.4f}  {np.median(r):.4f}  {r.min():.4f}-{r.max():.4f}"
                                      for r in ratio))
        if burning:
            power = float(next(x for x in text.splitlines() if x.startswith("fusion")).split()[3])
            print(f"         fusion power [MW] {power / 1e6:.2f}, TORAX {z['s_P_fusion'][-1] / 1e6:.2f}")


if __name__ == "__main__":
    {"run": run, "compare": lambda out: compare(out, sys.argv[3])}[sys.argv[1]](pathlib.Path(sys.argv[2]))
