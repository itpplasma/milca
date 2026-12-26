"""Growth rate of m = 1 in a straight pinch whose parallel pressure h = P(s) g(B) belongs to
particles with T_perp = T_par * t, from the linearised force
    rho dv/dt = curl(tau B) x B - (dh/ds) grad s,   tau = 1 - (dh/dB)/B,
with B = curl A, dA/dt = v x B - eta curl B and s carried by v. Chebyshev collocation over the
diameter, ideal wall at r = 1 or, for RESISTIVITY = free, vacuum outside and eta = 0. Units: radius 1, B = 1 on the axis, mu0 = rho = 1.

    uv run --with numpy --with scipy anisotropic_pinch.py T_PERP_OVER_T_PAR RESISTIVITY [POINTS]
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.special import kv, kvp

# Tangent of the field angle over r: the profile with a free edge has m = 1 far above m = 2.
K, CRITICAL, PRESSURE, TURN = 0.45, 0.8, (0.1, -0.1), (0.6, -0.3)
TURN_FREE = (0.3, 0.3)


def shape(b, t):
    """h/P and its first two derivatives in B, B >= CRITICAL."""
    d = 1 - t + t*b/CRITICAL
    return b/CRITICAL/d, (1 - t)/d**2/CRITICAL, -2*t*(1 - t)/d**3/CRITICAL**2


def equilibrium(t, radii):
    """|B|, s, the flux over 2 pi and ds/dr on the radii."""
    def slope(r, y, flux):
        b, c = y
        g, g1, g2 = shape(b, t)
        p, p1 = PRESSURE[0] + PRESSURE[1]*c/flux, PRESSURE[1]/flux
        turn = TURN[0] + TURN[1]*c/flux
        bz = b/np.sqrt(1 + (r*turn)**2)
        tau = 1 - p*g1/b
        return [(-tau*r*(turn*bz)**2 - p1*r*bz*(g - b*g1))/(b*(1 - p*g2)), r*bz]
    flux = 0.5
    for _ in range(50):
        run = solve_ivp(slope, (0, 1), [1, 0], args=(flux,), rtol=1e-13, atol=1e-14, dense_output=True)
        flux, old = run.y[1, -1], flux
        if abs(flux - old) < 1e-14:
            break
    b, c = run.sol(radii)
    return b, c/flux, flux


def growth(t, eta, n=80, free=False):
    # Even number of points on [-1, 1]; fields of m = 1 have the parity of r^0 (r and theta
    # components) or r^1 (z components and scalars).
    x = np.cos(np.pi*np.arange(n)/(n - 1))
    c = np.r_[2, np.ones(n - 2), 2]*(-1)**np.arange(n)
    dx = x[:, None] - x[None, :]
    full = np.outer(c, 1/c)/(dx + np.eye(n))
    full -= np.diag(full.sum(1))
    h = n//2
    r = x[:h]
    even = full[:h, :h] + full[:h, :h - 1:-1]
    odd = full[:h, :h] - full[:h, :h - 1:-1]
    one, zero = np.eye(h), np.zeros((h, h))

    b0, s, flux = equilibrium(t, r)
    g, g1, g2 = shape(b0, t)
    p, p1 = PRESSURE[0] + PRESSURE[1]*s, PRESSURE[1]
    turn = TURN[0] + TURN[1]*s
    bz = b0/np.sqrt(1 + (r*turn)**2)
    by = r*turn*bz
    tau = 1 - p*g1/b0
    s1 = r*bz/flux
    ky, kz = -even@(tau*bz), even@(r*tau*by)/r
    D = np.diag
    im, ik = 1j*D(1/r), -1j*K*one
    unit = np.eye(7*h).reshape(7, h, 7*h)
    v, potential, ds = unit[:3], unit[3:6], unit[6]

    def curl(a):
        # The r and theta components are even in r, the z component is odd.
        return np.array([im@a[2] - ik@a[1], ik@a[0] - odd@a[2],
                         D(1/r)@(odd@(D(r)@a[1])) - im@a[0]])

    def times(f, a):
        return D(f)@a

    def cross0(a):
        # a x (0, by, bz)
        return np.array([times(bz, a[1]) - times(by, a[2]), -times(bz, a[0]), times(by, a[0])])

    b = curl(potential)
    along = times(by/b0, b[1]) + times(bz/b0, b[2])
    dtau = -(times(p1*g1/b0, ds) + times(p*(g2/b0 - g1/b0**2), along))
    k1 = curl(np.array([times(tau, b[0]), times(tau, b[1]) + times(by, dtau),
                        times(tau, b[2]) + times(bz, dtau)]))
    # K0 x b with K0 = (0, ky, kz)
    force = cross0(k1) + np.array([times(ky, b[2]) - times(kz, b[1]), times(kz, b[0]), -times(ky, b[0])])
    force[0] -= times(p1*g1*s1, along) + times(p1*g, odd@ds)
    force[1] -= times(p1*g, im@ds)
    force[2] -= times(p1*g, ik@ds)
    dadt = cross0(v) - eta*curl(b)
    a = np.concatenate([*force, *dadt, -times(s1, v[0])])
    m = np.eye(7*h, dtype=complex)
    # Conducting wall at r = 1, the first point: v_r = 0 and no tangential potential.
    for row in (0, 4*h, 5*h):
        a[row], m[row] = unit.reshape(7*h, 7*h)[row], 0
    if free:
        # The total pressure (dh/ds - B d2h/dB/ds) s1 + B.b, s1 = -ds/dr xi, meets B.b of the vacuum
        # field grad (C K_1(K r)) with the normal component i (k.B) xi. P(1) = 0.
        kb = by[0] - K*bz[0]
        outside = kb**2*kv(1, K)/(K*kvp(1, K))/s1[0]
        a[0] = (p1*(g - b0*g1)[0] - outside)*ds[0] + by[0]*b[1][0] + bz[0]*b[2][0]
        a[4*h], m[4*h] = dadt[1][0], unit[4][0]
        a[5*h], m[5*h] = dadt[2][0], unit[5][0]
    values = eig(a, m, right=False)
    values = values[np.isfinite(values) & (abs(values) < 1e6)]
    return values[np.argmax(values.real)]


if __name__ == '__main__':
    t, free = float(sys.argv[1]), sys.argv[2] == 'free'
    eta = 0 if free else float(sys.argv[2])
    if free:
        TURN = TURN_FREE
    print(f'toroidal flux over 2 pi: {equilibrium(t, np.array([1.0]))[2]:.10f}')
    for n in ([int(sys.argv[3])] if len(sys.argv) > 3 else [40, 60, 80, 120]):
        rate = growth(t, eta, n, free)
        print(f'{n:4d} points: growth {rate.real:.7e}, frequency {rate.imag:.2e}, squared {rate.real**2:.6e}')
