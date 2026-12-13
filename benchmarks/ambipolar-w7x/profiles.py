"""Profile table of the W7-X hydrogen case of Kuczynski et al., Nucl. Fusion
64 (2024) 046023, Fig. 1(a), for dk_ambipolar_profile.

The analytic forms in rho = r/a are those of GORILLA_APPLETS
(github.com/itpplasma/GORILLA_APPLETS, MIT, branch scef_benchmark, commit
1999be1f, SRC/self_consistent_electric_field/scef_target_profiles_mod.f90).

Usage: python profiles.py A RHO1 RHO2 ... > table.txt
Columns: rho, n [m^-3], dn/dr [m^-4], T_i [eV], dT_i/dr [eV/m], T_e [eV],
dT_e/dr [eV/m], with r = a rho.
"""
import math
import sys


def density(x):
    return 3.7e19 * (0.74 + 0.26 * (1 - x**2.5)**1.5 - 0.06 * (1 - math.exp(-4 * x * x)))


def density_x(x):
    return 3.7e19 * (0.26 * 1.5 * (1 - x**2.5)**0.5 * (-2.5 * x**1.5)
                     - 0.06 * 8 * x * math.exp(-4 * x * x))


def ion(x):
    return 1770 * (0.06 + 0.94 * (1 - x**2.9)**2)


def ion_x(x):
    return 1770 * 0.94 * 2 * (1 - x**2.9) * (-2.9 * x**1.9)


def electron(x):
    return ion(x) + 3190 * (1 - x**2.1)**5.4


def electron_x(x):
    return ion_x(x) + 3190 * 5.4 * (1 - x**2.1)**4.4 * (-2.1 * x**1.1)


def main(a, rhos):
    h = 1e-6
    for x in rhos:
        for f, df in ((density, density_x), (ion, ion_x), (electron, electron_x)):
            fd = (f(x + h) - f(x - h)) / (2 * h)
            assert abs(fd - df(x)) <= 1e-6 * max(abs(df(x)), abs(f(x))), (f.__name__, x)
        print(f"{x:.6f} {density(x):.8e} {density_x(x) / a:.8e} {ion(x):.8e} "
              f"{ion_x(x) / a:.8e} {electron(x):.8e} {electron_x(x) / a:.8e}")


if __name__ == "__main__":
    main(float(sys.argv[1]), [float(v) for v in sys.argv[2:]])
