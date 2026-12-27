"""Loop voltage of a circular tokamak at uniform temperature and density, reference of
test_steady_plasma: j along the field is sigma V/(2 pi R) with the conductivity (17), (18) of Redl et
al., Phys. Plasmas 28, 022502 (2021), on concentric circles with B = B0/(1 + r/R cos theta).

usage: ohmic.py R a B I T n"""
import sys
import numpy as np

major, minor, field, current, temperature, density = map(float, sys.argv[1:])
mu0 = 4e-7*np.pi
x, w = np.polynomial.legendre.leggauss(60)
r = minor*(1 + x)/2; w = w*minor/2
theta = 2*np.pi*(np.arange(400) + 0.5)/400


def trapped(eps):
    b = 1/(1 + eps*np.cos(theta)); jac = 1/b**2
    mean = lambda f: np.sum(f*jac)/np.sum(jac)
    y, v = np.polynomial.legendre.leggauss(200)
    y = (1 + y)/2; v = v/2  # lambda = (1 - y^2)/bmax removes the square root at the end
    lam = (1 - y**2)/b.max()
    below = np.array([mean(np.sqrt(np.maximum(1 - l*b, 0))) for l in lam])
    return 1 - 0.75*mean(b**2)*np.sum(v*lam/below*2*y/b.max())


ft = np.array([trapped(e) for e in r/major])
log = 31.3 - np.log(np.sqrt(density)/temperature)
spitzer = 1.9012e4*temperature**1.5/((0.58 + 0.74/1.76)*log)
q = np.full_like(r, 2*np.pi*minor**2*field/(mu0*major*current))
for _ in range(50):
    nue = 6.921e-18*q*major*density*log/(temperature**2*(r/major)**1.5)
    f = ft/(1 + 0.25*(1 - 0.7*ft)*np.sqrt(nue) + 0.61*(1 - 0.41*ft)*nue)
    sigma = spitzer*(1 - 1.21*f + 0.54*f**2 - 0.33*f**3)
    voltage = 2*np.pi*major*current/np.sum(w*2*np.pi*r*sigma)
    # enclosed current at each radius from the primitive of a fit of sigma in sqrt(r)
    fit = np.polynomial.Polynomial.fit(np.sqrt(r), sigma, 8).convert().coef
    inside = sum(c*2*np.pi*r**(k/2 + 2)/(k/2 + 2) for k, c in enumerate(fit))*voltage/(2*np.pi*major)
    q = 2*np.pi*r**2*field/(mu0*major*inside)
print(f'loop voltage {voltage:.6e} V, Spitzer {2*major*current/(minor**2*spitzer):.6e} V, '
      f'q {q[0]:.4f} to {q[-1]:.4f}')
