"""Stopping cross section of Suzuki et al. (1998), (24), (26), (28), from tables 2 and 3.

Written from the paper apart from MILCA. python -I suzuki.py prints the reference values [1e-20 m^2]
of test_neutral_beam. Density in 1e19 m^-3, energy per mass number and temperature in keV.
"""
from math import exp, log

# (hydrogen isotope): A below and above 100 keV
A = {
    1: ((-52.9, -1.36, .0719, .0137, .454, .403, -.22, .0666, -.0677, -.00148),
        (12.7, 1.25, .452, .0105, .547, -.102, .36, -.0298, -.0959, .00421)),
    2: ((-67.9, -1.22, .0814, .0139, .454, .465, -.273, .0751, -.063, -.000508),
        (14.1, 1.11, .408, .0105, .547, -.0403, .345, -.0288, -.0971, .00474)),
}
# Carbon: B_ijk with k fastest, then j, then i
CARBON = ((.161, .0598, -.00336, -.00426, -.157, -.0396, .0046, .00219, .0391, .00711, -.00144,
           -.000385),
          (-1.01, -.00865, -.124, -.0145, .391, .0161, .0298, .00332, -.0248, -.00104, -.00152,
           -.000189))


def cross_section(isotope, energy, density, temperature, zeff):
    a, b = A[isotope][energy >= 100], CARBON[energy >= 100]
    e, u, n = log(energy), log(temperature), log(density)
    hydrogen = (a[0]/energy*(1 + a[1]*e + a[2]*e**2)
                * (1 + (1 - exp(-a[3]*density))**a[4]*(a[5] + a[6]*e + a[7]*e**2))
                * (1 + a[8]*u + a[9]*u**2))
    impurity = sum(b[4*i + 2*j + k]*e**i*n**j*u**k
                   for i in range(3) for j in range(2) for k in range(2))
    return hydrogen*(1 + (zeff - 1)*impurity)


if __name__ == "__main__":
    for case in ((1, 50, 5, 2, 1), (2, 40, 5, 2, 2), (1, 350, 2, 4, 2), (2, 175, 10, 10, 1)):
        print(*case, repr(cross_section(*case)))
