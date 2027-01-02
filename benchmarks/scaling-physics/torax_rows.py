"""Confinement time of the rows of transport_mean with the transport of TORAX instead of profile_transport.

Usage: torax_rows.py ROWS.csv OUTPUT.csv qlknn|bohm_gyrobohm [PART PARTS [CELLS [FINER]]]. ROWS.csv: output of `transport_mean groups.csv ROWS.csv 4 3`
or with the closed laws. TORAX 2.0.0, https://github.com/google-deepmind/torax (Apache 2.0), run only; qlknn: QLKNN 7/11 of
fusion_surrogates (Apache 2.0), a fit to quasilinear gyrokinetic fluxes. Settings as in transport_mean (protocol.md, section 3): density,
temperature at rho = 0.9, heating, effective charge, size, field and current. The energy outside of rho = 0.9 is the
same number. 300 steps of a tenth of the closed confinement time, FINER times as many and as short. Of TORAX are the equations,
grid, collisional transport, exchange between electrons and ions and the turbulence.
"""
import csv
import sys

import numpy as np

MU0, QE = 4e-7 * np.pi, 1.602176634e-19
EDGE, ZEFF, DROP, SHARE, WIDTH = 0.9, 2.0, 0.3, 0.5, 0.4


def case(row, model, cells, finer):
    current, field, density, power, major, _, kappa, eps, mass = (
        float(row[c]) for c in ("IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"))
    field, current = abs(field), abs(current)
    a = eps * major
    bp = MU0 * current * 1e6 / (2 * np.pi * a * np.sqrt((1 + kappa**2) / 2))
    pressure = (8.12 * 0.076**0.75 * current * field / (100 * a) * bp**-0.75)**1.6 / (2 * MU0)
    top = density * 1e19 / (1 - DROP / 3)
    at_edge = top * (1 - DROP * EDGE**2)
    impurity = (ZEFF - 1) / 30
    edge = pressure / (at_edge * (2 - 5 * impurity) * QE) / 1e3
    q = np.pi * a**2 * field * (1 + kappa**2) / (MU0 * major * current * 1e6)
    rho = np.linspace(0, 1, 21)
    light = min(max(mass, 1.0), 3.0)
    ions = {"H": 2 - light, "D": light - 1} if light <= 2 else {"D": 3 - light, "T": light - 2}
    ions = {k: v for k, v in ions.items() if v > 1e-6}
    step = float(row["TAUSIM"]) / (10 * finer)
    transport = {"qlknn": {
        "qlknn": {"model_name": "qlknn", "DV_effective": True, "avoid_big_negative_s": True, "rho_min": 0.15},
        "centre": {"model_name": "prescribed", "chi_i": 1.0, "chi_e": 1.0, "D_e": 0.25, "V_e": 0.0, "rho_max": 0.15}},
        "bohm_gyrobohm": {"bohm_gyrobohm": {"model_name": "bohm_gyrobohm"}}}[model]
    outside = 1.5 * pressure * 2 * np.pi**2 * major * a**2 * kappa * (1 - EDGE) * (1 + 2 * EDGE) / 3
    return outside, power * 1e6, {
        "profile_conditions": {
            "I_p": current * 1e6, "psi_source": "j", "current_profile_nu": max(q - 1, 0.1),
            "T_i_right_bc": 0.1 * edge, "T_e_right_bc": 0.1 * edge,
            "T_i": {0.0: 3 * edge, EDGE: edge, 1.0: 0.1 * edge}, "T_e": {0.0: 3 * edge, EDGE: edge, 1.0: 0.1 * edge},
            "n_e": dict(zip(rho.tolist(), (top * (1 - DROP * rho**2)).tolist())), "n_e_right_bc": top * (1 - DROP)},
        "plasma_composition": {"main_ion": ions, "impurity": {"impurity_mode": "fractions", "species": "C"}, "Z_eff": ZEFF},
        "numerics": {"evolve_ion_heat": True, "evolve_electron_heat": True, "evolve_current": False, "evolve_density": False, "T_min_eV": 0.1},
        "geometry": {"model_name": "circular", "n_rho": cells, "elongation_LCFS": kappa, "R_major": major, "a_minor": a,
                     "B_0": field},
        "sources": {"generic_heat": {"P_total": power * 1e6, "gaussian_width": WIDTH, "gaussian_location": 0.0,
                                     "electron_heat_fraction": SHARE}, "ei_exchange": {}},
        "neoclassical": {"transport": {"model_name": "angioni_sauter"}},
        "pedestal": {"structure_model": {"model_name": "set_T_top_n_top", "T_i_top": edge, "T_e_top": edge, "n_e_top": at_edge,
                                         "rho_norm_top": EDGE}},
        "transport": {"chi_min": 1e-3, "chi_max": 1e3, "core_transport_models": transport},
        "solver": {"solver_type": "linear", "use_fixed_point": True, "n_fixed_point_iterations": 10, "use_pereverzev": True},
        "time_step_calculator": {"calculator_type": "fixed", "dt": step, "t_final": 300 * finer * step}}


def main():
    import torax

    part, parts, cells, finer = [int(v) for v in sys.argv[4:]] + [0, 1, 50, 1][len(sys.argv) - 4:]
    with open(sys.argv[1], newline="") as file:
        rows = list(csv.DictReader(file))[part::parts]
    done = []
    for row in rows:
        outside, power, config = case(row, sys.argv[3], cells, finer)
        history = torax.run_simulation(torax.ToraxConfig.from_dict(config), progress_bar=False)
        tree = history.simulation_output_to_xr()
        profiles = tree["profiles"]
        if len(profiles["time"]) < 20 * finer:
            print(row["DEVICE"], row["SHOT"], "no steady state", file=sys.stderr, flush=True)
            continue
        rho, volume = tree.coords["rho_norm"].values, profiles["volume"].values[-1]
        fine = np.linspace(0, EDGE, 901)
        v = np.interp(fine**2, rho**2, volume)
        energy = []
        for p in profiles["pressure_thermal_total"].values[[-20 * finer, -1]]:
            p = np.interp(fine, rho, p)
            energy.append(1.5 * np.sum((p[1:] + p[:-1]) / 2 * np.diff(v)))
        row["CLOSED"] = row["TAUSIM"]
        row["TAUSIM"] = (energy[1] + outside) / power
        row["CHANGE"] = energy[1] / energy[0] - 1
        print(row["DEVICE"], row["SHOT"], row["TAUTH"], row["CLOSED"], row["TAUSIM"], row["CHANGE"], flush=True)
        done.append(row)
    with open(sys.argv[2], "w", newline="") as file:
        table = csv.DictWriter(file, done[0].keys(), lineterminator="\n")
        table.writeheader()
        table.writerows(done)


if __name__ == "__main__":
    main()
