"""Temperatures of Wendelstein 7-X plasmas with electron heating.

    uv run --no-project --with numpy,netCDF4 python wendelstein.py WORK_DIR PROFILE_TRANSPORT [WOUT [MODEL [CASE]]]

Measured values from the text of Beurskens et al., Nucl. Fusion 61, 116072 (2021), CC BY 3.0: the
power scan in helium (section 6, Fig. 7) and the hydrogen plasma of Fig. 3. The electron density and
the temperature at r/a = 0.6, where T_e = T_i, are read from both figures. The absorbed power density
exp(-((rho - 0.12)/0.12)^2) follows Fig. 3(a), and its integral Fig. 7(d) within 0.1 of the
total. The other conditions are
those of the simulations there: T = 100 eV at the edge, half of the power radiated between
r/a = 0.8 and 1, effective ripple 0.8 %. The coefficients are the defaults of profile_transport,
which come from tokamaks. The second set replaces its turbulence by the two diffusivities of the
publication, chi_i = sqrt(m) T_i^1.5/(e a B^2) and chi_e = 0.7 m^2/s. The third set takes the ion
law from the field lines of the VMEC file WOUT, scaled to 2.5 T on the axis, in the table of
docs/profile-transport.md equilibria/wout_w7x_standardConfig.nc of github.com/landreman/sfincs (BSD
2-Clause), the standard configuration without pressure. The fourth takes the fluxes of linear modes
at 4 radii of that file. WORK_DIR keeps the profiles of each run.
"""

import pathlib
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from scaled_wout import scaled_wout  # noqa: E402

MAJOR, MINOR, FIELD = 5.5, 0.52, 2.5
RADII = (0, 0.3, 0.6, 0.95)  # of the density
# Power [W], T_e and T_i on the axis and T at 0.6 [keV], mean ion mass, effective charge, stored energy [MJ],
# electron density at RADII [1e19 m^-3], reading error 0.2
CASES = {
    "helium 1.2 MW": (1.2e6, 1.3, 1.2, 0.48, 3.1, 1.82, None, (8.0, 7.3, 5.9, 3.7)),
    "helium 3.9 MW": (3.9e6, 3.0, 1.7, 0.85, 3.1, 1.82, 0.52, (7.7, 7.0, 5.6, 4.5)),
    "hydrogen 3.9 MW": (3.9e6, 3.3, 1.6, 0.8, 1.5, 1.3, 0.52, (6.5, 6.2, 5.3, 4.1)),
}
MODELS = {
    "default": {},
    "published": {"model%q_exponent": 0, "model%stiffness_i": 0, "model%stiffness_e": 0,
                  "model%residual_e": 0, "model%residual_i": MAJOR / MINOR, "model%chi_e": 0.7},
}


def integral(f, x):
    """Trapezoidal rule, whose name in numpy differs between versions 1 and 2"""
    return ((f[1:] + f[:-1]) / 2 * np.diff(x)).sum()


def main():
    work, program = pathlib.Path(sys.argv[1]), str(pathlib.Path(sys.argv[2]).resolve())
    work.mkdir(parents=True, exist_ok=True)
    rho = np.linspace(0.01, 1, 100)
    slope = 4 * np.pi**2 * MAJOR * MINOR**2 * rho
    print("model       case              T_e [keV]   measured   T_i [keV]   measured   "
          "T_e, T_i at 0.6  measured   W [MJ]  measured")
    models = dict(MODELS)
    if len(sys.argv) > 3:
        wout = work.resolve() / "wout_scaled.nc"
        scaled_wout(sys.argv[3], wout, FIELD)
        models["field lines"] = {"equilibrium": f"'{wout}'", "line_turbulence": "T"}
        models["modes"] = {"equilibrium": f"'{wout}'", "mode_radii": 4}
    if len(sys.argv) > 4:
        models = {sys.argv[4]: models[sys.argv[4]]}
    for model, changes in models.items():
        for case, (power, te, ti, middle, mass, zeff, energy, density) in CASES.items():
            if len(sys.argv) > 5 and sys.argv[5] != case:
                continue
            heating = np.exp(-((rho - 0.12) / 0.12)**2)
            heating *= power / integral(heating * slope, rho)
            loss = np.where(rho >= 0.8, 1.0, 0.0)
            loss *= 0.5 * power / integral(loss * slope, rho)
            ones = np.ones(len(rho))
            shape = np.polyfit(np.square(RADII), density, 2)
            settings = {
                "major": MAJOR, "field": FIELD, "edge_te": 100,
                "edge_ti": 100, "centre": 3e3, "model%mass": mass, "model%zeff": zeff,
                "model%impurity_charge": 2, "model%ripple": 0.008**1.5, "model%harmonic": 0.5,
                "model%bremsstrahlung": 0,
            } | changes
            # The volume of WOUT differs from that of the torus, so the second run rescales the power
            for last in (False, True):
                # The modes take minutes and do not change the power
                (work / "input.nml").write_text("&profiles table = 'table.txt'" + "".join(
                    f"\n  {k} = {v}" for k, v in settings.items()
                    if last or k != "mode_radii") + "\n/\n")
                np.savetxt(work / "table.txt", np.column_stack([
                    rho, slope, ones / MINOR**2, MINOR * rho, 1 / (0.87 + 0.13 * rho**2),
                    1e19 * np.polyval(shape, rho**2), heating, 0 * rho, loss, 0 * rho]), fmt="%.8e")
                text = subprocess.run([program, "input.nml"], cwd=work, capture_output=True, text=True,
                                      check=True).stdout
                total = [float(next(v for v in text.splitlines() if v.startswith(k)).split()[2])
                         for k in ("heating power", "radiated power")]
                heating *= power / total[0]
                loss *= 0.5 * power / total[1]
            (work / f"{model} {case}.txt".replace(" ", "-")).write_text(text)
            axis = [float(v) for v in text.splitlines()[1].split()]
            lines = np.array([[float(v) for v in line.split()[:3]] for line in
                              text.split("\n\n")[0].splitlines()[1:] if line.strip()])
            half = [np.interp(0.6, lines[:, 0], lines[:, k]) / 1e3 for k in (1, 2)]
            stored = next(v for v in text.splitlines() if v.startswith("stored")).split()[3]
            errors = np.hypot(axis[5], axis[6]), np.hypot(axis[8], axis[9])
            print(f"{model:11} {case:16} {axis[1] / 1e3:5.2f}+-{axis[1] / 1e3 * errors[0]:4.2f}  {te:6.1f}"
                  f"     {axis[2] / 1e3:5.2f}+-{axis[2] / 1e3 * errors[1]:4.2f}  {ti:6.1f}"
                  f"     {half[0]:5.2f} {half[1]:5.2f}      {middle:5.2f}    {float(stored) / 1e6:6.2f}  {energy or '-'}")


if __name__ == "__main__":
    main()
