"""Diffusion of the current in one tokamak with TORAX and current_diffusion.

TORAX, https://github.com/google-deepmind/torax, Apache 2.0, v2.0.0, commit fcd40a62. In an
environment with torax, scipy and netCDF4, with the VMEC file of equilibrium.nml:

    python -I torax_case.py WOUT CURRENT_DIFFUSION OUT_DIR

Surface averages of the VMEC file go to TORAX as a table of CHEASE type. TORAX takes the Spitzer
resistivity of its own profiles, a polynomial in the toroidal flux through it goes to
current_diffusion, whose inputs are left in OUT_DIR, the place of the VMEC file. Two cases start from
the current of the equilibrium: the enclosed current or the loop voltage is held. The table of both, with the convergence of TORAX, goes to OUT_DIR/torax.csv.
"""

import pathlib
import subprocess
import sys

import netCDF4
import numpy as np
from scipy.interpolate import CubicSpline

MU0 = 4e-7 * np.pi
R0, B0 = 3.0, 2.5
DURATION, VOLTAGE, OUTPUTS = 10.0, 0.3, 5
CASES = {"held current": None, "held voltage": VOLTAGE}
# Cells and time step [s] of TORAX, the finest last
GRIDS = [(50, 0.04), (100, 0.02), (200, 0.01)]
TAYLOR = 10


def surfaces(wout, count=401, angles=256, field=False):
    """Averages over the flux surfaces of an axisymmetric VMEC file at equal steps in rho, with field
    instead rho, the squared field and the Jacobian at equal steps in the angle."""
    with netCDF4.Dataset(wout) as f:
        m = np.array(f["xm"][:])
        rmnc, zmns = np.array(f["rmnc"][:]), np.array(f["zmns"][:])
        phi, iotaf = np.array(f["phi"][:]), np.array(f["iotaf"][:])
    s = np.linspace(0, 1, len(phi))
    rho = np.linspace(0, 1, count)[1:]
    theta = 2 * np.pi * np.arange(angles) / angles
    cos, sin = np.cos(np.outer(m, theta)), np.sin(np.outer(m, theta))

    def harmonics(c):
        # c/rho^m is smooth in s next to the axis, for m above 2 the power 2 or 3 is enough
        power = np.where(m > 3, 2 + m % 2, m)
        value, slope = np.empty((count - 1, len(m))), np.empty((count - 1, len(m)))
        for k, p in enumerate(power):
            first = 1 if p > 0 else 0
            g = CubicSpline(s[first:], c[first:, k] / s[first:] ** (p / 2))
            value[:, k] = rho**p * g(rho**2)
            slope[:, k] = p * rho ** (p - 1) * g(rho**2) + 2 * rho ** (p + 1) * g(rho**2, 1)
        return value, slope

    (r, r_rho), (z, z_rho) = harmonics(rmnc), harmonics(zmns)
    big_r = r @ cos
    jac = np.abs(big_r * ((-r * m) @ sin * (z_rho @ sin) - r_rho @ cos * ((z * m) @ cos)))
    arc = np.hypot((-r * m) @ sin, (z * m) @ cos)
    step = 2 * np.pi / angles
    weight = jac.sum(1)
    mean = lambda f: (f * jac).sum(1) / weight
    flux = abs(phi[-1])
    f_pol = 2 * flux * rho / ((jac / big_r**2).sum(1) * step)
    # Gradient of the poloidal flux over 2 pi
    grad = (np.abs(CubicSpline(s, iotaf)(rho**2)) * flux / np.pi * rho)[:, None] * big_r * arc / jac
    poloidal = grad / big_r
    b2 = poloidal**2 + (f_pol[:, None] / big_r) ** 2
    if field:
        return rho, b2, jac
    psi = CubicSpline(s, np.abs(iotaf)).antiderivative()(rho**2) * flux / (2 * np.pi)
    return {
        "PSIchease=psi/2pi": psi / (R0**2 * B0),
        "Ipprofile": (poloidal * arc).sum(1) * step / (R0 * B0),
        "RHO_TOR=sqrt(Phi/pi/B0)": rho * np.sqrt(flux / np.pi / B0) / R0,
        "R_INBOARD": big_r.min(1) / R0,
        "R_OUTBOARD": big_r.max(1) / R0,
        "T=RBphi": f_pol / (R0 * B0),
        "Int(Rdlp/|grad(psi)|)=Int(Jdchi)": (arc / poloidal).sum(1) * step * B0 / R0,
        "<1/R>profile": mean(1 / big_r) * R0,
        "<1/R**2>": mean(1 / big_r**2) * R0**2,
        "<Bp**2>": mean(poloidal**2) / B0**2,
        "<|grad(psi)|>": mean(grad) / (R0 * B0),
        "<|grad(psi)|**2>": mean(grad**2) / (R0 * B0) ** 2,
        "<B**2>": mean(b2) / B0**2,
        "<1/B**2>": mean(1 / b2) * B0**2,
        "delta_upper": 0 * rho,
        "delta_bottom": 0 * rho,
        "elongation": np.ptp(z @ sin, axis=1) / np.ptp(big_r, axis=1),
    }


def torax(table, voltage, cells, dt):
    """Times, normalised radius of the faces, iota (time, face), current [A], conductivity [S/m]."""
    import torax

    rho = np.linspace(0, 1, 401)
    temperature = 1 + 3 * (1 - rho**2) ** 2
    edge = {"I_p": float(table["Ipprofile"][-1] * R0 * B0 / MU0), "psi_source": "geometry"}
    if voltage is not None:
        edge |= {"psi_bc_source": "v_loop", "v_loop_lcfs": voltage}
    config = {
        "profile_conditions": edge | {
            "T_i": (rho, temperature), "T_e": (rho, temperature), "T_i_right_bc": 1.0,
            "T_e_right_bc": 1.0, "n_e": {0.0: 5e19, 1.0: 5e19}, "n_e_right_bc": 5e19,
        },
        "plasma_composition": {"main_ion": "D", "Z_eff": 1.5},
        "numerics": {"evolve_ion_heat": False, "evolve_electron_heat": False, "evolve_current": True,
                     "evolve_density": False},
        "geometry": {"model_name": "chease", "chease_data": table, "R_major": R0, "a_minor": 1.0,
                     "B_0": B0, "n_rho": cells},
        "neoclassical": {"conductivity": {"model_name": "sauter", "neoclassical_correction": False},
                         "bootstrap_current": {"model_name": "zeros"}},
        "sources": {}, "pedestal": {}, "transport": {},
        "solver": {"solver_type": "linear", "theta_implicit": 0.5},
        "time_step_calculator": {"calculator_type": "fixed", "dt": dt, "t_final": DURATION},
    }
    tree = torax.run_simulation(torax.ToraxConfig.from_dict(config)).simulation_output_to_xr()
    p = tree["profiles"]
    at = [int(np.argmin(np.abs(tree.coords["time"].values - DURATION * k / OUTPUTS)))
          for k in range(OUTPUTS + 1)]
    return (tree.coords["time"].values[at], p["q"].coords["rho_face_norm"].values,
            1 / p["q"].values[at], p["I_p_profile"].values[at, -1], p["sigma_parallel"].values[0],
            p["sigma_parallel"].coords)


def milca(program, wout, out, voltage, resistivity):
    """Current [A] and iota at the radii of the output over time, knots in s and final iota there."""
    text = [f"&diffusion equilibrium = '{wout.name}', duration = {DURATION}, outputs = {OUTPUTS}",
            "  resistivity = " + ", ".join(f"{c:.15e}" for c in resistivity)]
    if voltage is not None:
        # The chart of VMEC is left-handed, so a positive current there runs against zeta
        text += [f"  hold_current = F, loop_voltage = {-voltage}"]
    deck = "held-current.nml" if voltage is None else "held-voltage.nml"
    (out / deck).write_text("\n".join(text) + "\n/\n")
    run = subprocess.run([program, deck], cwd=out, capture_output=True, text=True, check=True)
    rows = np.array([[float(x) for x in line.split()] for line in run.stdout.splitlines()
                     if not line.startswith("#")])
    profile = (out / "current_diffusion_profiles.nml").read_text()
    values = profile.split("iota_values =")[1].split("iota_slopes")[0].replace("\n", " ")
    iota = np.array([float(x) for x in values.split(",") if x.strip()])
    return rows, np.linspace(0, 1, len(iota)), iota


def main(wout, program, out):
    wout, program, out = (pathlib.Path(x).resolve() for x in (wout, program, out))
    table = surfaces(wout)
    lines = ["case,cells,dt_s,quantity,place,milca,torax,difference_percent"]
    for case, voltage in CASES.items():
        for cells, dt in GRIDS:
            time, faces, iota, current, sigma, coords = torax(table, voltage, cells, dt)
            rho = coords[[d for d in coords if "rho" in str(d)][0]].values if len(sigma) != len(faces) else faces
            fit = np.polynomial.polynomial.polyfit(rho**2, 1 / sigma, TAYLOR - 1, w=sigma)
            own = np.polynomial.polynomial.polyval(rho**2, fit)
            rows, s, final = milca(program, wout, out, voltage, fit)
            def add(quantity, place, own, other):
                lines.append(f"{case},{cells},{dt},{quantity},{place},{own:.7g},{other:.7g},"
                             f"{100 * (own / other - 1):.4f}")

            worst = np.abs(own * sigma - 1).argmax()
            for place, k in (("axis", 0), ("edge", -1), ("largest difference", worst)):
                add("resistivity [Ohm m]", place, own[k], 1 / sigma[k])
            for k, t in enumerate(time):
                add("current [A]", f"t = {t:.3g} s", abs(rows[k, 1]), current[k])
            for start in (True, False):
                spline = CubicSpline(faces[1:] ** 2, iota[0 if start else -1][1:])
                if start:
                    for column, x in ((3, 0.25), (4, 0.5), (5, 0.75)):
                        add("iota at the start", f"s = {x}", abs(rows[0, column]), float(spline(x)))
                else:
                    for x, y in list(zip(s, final))[1::3]:
                        add("iota at the end", f"s = {x:.2f}", abs(y), float(spline(x)))
    (out / "torax.csv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(*sys.argv[1:4])
