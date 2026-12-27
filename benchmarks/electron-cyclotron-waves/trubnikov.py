"""Root of the exact relativistic dispersion relation next to a cold wave.

uv run --no-project --with scipy python -I trubnikov.py            the reference values of test_ec_waves
uv run --no-project --with RAYTRAX python -I trubnikov.py raytrax  the absorption of raytrax beside them

Dielectric tensor of a Maxwell-Juettner plasma as one integral (Trubnikov): with l = N_perp/Y and
R = (mu - i s)^2 + 2 l^2 (1 - cos Y s) + N_par^2 s^2

    eps = 1 + i mu^2 X/K_2(mu) int_0^inf ds [K_2(sqrt R)/R T1 - K_3(sqrt R)/R^(3/2) T2],

T1 the rotation by Y s about the field and T2_ij = a_i b_j, a = (l sin Y s, l (1 - cos Y s), N_par s),
b = (l sin Y s, -l (1 - cos Y s), N_par s). It holds for any Larmor radius and any temperature.
"""
import sys

import numpy as np
from scipy.special import kve

REST = 510.99895  # keV
CASES = [  # mode, X, Y, N_par, T_e [keV]
    ("O", 0.3085, 0.505, 0.264, 0.5), ("O", 0.3085, 0.505, 0.264, 2.0), ("O", 0.3085, 0.505, 0.264, 5.0),
    ("O", 0.3085, 0.515, 0.264, 5.0), ("O", 0.3085, 0.505, 0.264, 10.0), ("X", 0.0123, 0.507, 0.25, 0.4),
    ("X", 0.0123, 0.509, 0.25, 0.4), ("X", 0.0098, 0.4995, 0.24, 0.17), ("X", 0.0098, 0.5015, 0.245, 0.17),
    ("X", 0.15, 0.505, 0.264, 5.0), ("X", 0.15, 0.52, 0.264, 10.0),
    ("O", 0.2, 0.97, 0.3, 5.0), ("O", 0.2, 0.97, 0.3, 20.0), ("O", 0.2, 0.92, 0.4, 20.0),
]


def tensor(x, y, npar, nperp, mu, top=6000.0, step=0.02):
    s = np.arange(0, top + step / 2, step)
    w = np.full_like(s, 2.0)
    w[1::2] = 4
    w[0] = w[-1] = 1
    # A smooth end of the slowly decaying oscillation
    w *= step / 3 * np.where(s < top / 2, 1, (1 + np.cos(np.pi * (2 * s / top - 1))) / 2)
    l, c, d = nperp / y, 1 - np.cos(y * s), np.sin(y * s)
    r = np.sqrt((mu - 1j * s) ** 2 + 2 * l**2 * c + npar**2 * s**2)
    k2, k3 = kve(2, r) * np.exp(mu - r) / r**2, kve(3, r) * np.exp(mu - r) / r**3
    total = lambda t1, t2: 1j * mu**2 * x / kve(2, mu) * np.sum(w * (k2 * t1 - k3 * t2))
    return dict(xx=1 + total(1 - c, l**2 * d**2), yy=1 + total(1 - c, -(l**2) * c**2),
                zz=1 + total(1, npar**2 * s**2), xy=total(-d, -(l**2) * d * c),
                xz=total(0, l * npar * s * d), yz=total(0, l * npar * s * c))


def cold(mode, x, y, npar):
    p = npar**2
    delta = np.sqrt((1 - p) ** 2 + 4 * p * (1 - x) / y**2)
    if mode == "O":
        return 1 - x + 2 * x * p / (1 + p + delta) - p
    return 1 - x - x * y**2 * (1 + p + delta) / (2 * (1 - x - y**2)) - p


def exact(mode, x, y, npar, mu):
    """N_perp^2 followed from the cold root while the thermal part of the tensor is switched on."""
    q = cold(mode, x, y, npar)
    nperp = np.sqrt(q)
    hot = tensor(x, y, npar, nperp, mu)
    zero = dict(xx=1 - x / (1 - y**2), yy=1 - x / (1 - y**2), zz=1 - x, xy=1j * x * y / (1 - y**2), xz=0, yz=0)

    def root(e, q):
        def determinant(q):
            u, v = np.sqrt(q) * (npar + e["xz"] / nperp), np.sqrt(q) * e["yz"] / nperp
            return np.linalg.det(np.array([[e["xx"] - npar**2, e["xy"], u],
                                           [-e["xy"], e["yy"] - npar**2 - q, v], [u, -v, e["zz"] - q]]))
        for _ in range(50):
            h = 1e-6
            q = q - determinant(q) * 2 * h / (determinant(q + h) - determinant(q - h))
        return q

    q = q + 0j
    for a in np.linspace(0, 1, 101):
        q = root({k: (1 - a) * zero[k] + a * hot[k] for k in hot}, q)
    return q


def raytrax_rate(mode, x, y, npar, nperp, t):
    """Im N_perp^2 = alpha |dD/dN|/(2 k) of raytrax."""
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    from raytrax.physics.absorption import absorption_coefficient
    f, charge, mass = 140e9, 1.602176634e-19, 9.1093837015e-31
    b = y * 2 * np.pi * f * mass / charge
    n = x * 8.8541878188e-12 * mass * (2 * np.pi * f / charge) ** 2
    index = lambda v: v @ v - (cold(mode, x, y, v[2] / 1.0) + v[2] ** 2)
    v, g = np.array([nperp, 0, npar]), np.zeros(3)
    for i in range(3):
        e = np.eye(3)[i] * 1e-6
        g[i] = (index(v + e) - index(v - e)) / 2e-6
    alpha = absorption_coefficient(jnp.array(v), jnp.array([0, 0, b]), n / 1e20, t, f, mode, max_harmonic=3)
    return float(alpha) * np.linalg.norm(g) * 299792458.0 / (4 * np.pi * f)


for mode, x, y, npar, t in CASES:
    q = exact(mode, x, y, npar, REST / t)
    line = f"{mode} {x:7.4f} {y:6.3f} {npar:6.3f} {t:5.2f}  {q.real:.6f} {q.imag:.5e}"
    if len(sys.argv) > 1:
        rate = raytrax_rate(mode, x, y, npar, np.sqrt(cold(mode, x, y, npar)), t)
        line += f"  raytrax {rate:.5e} {rate / q.imag:.4f}"
    print(line)
