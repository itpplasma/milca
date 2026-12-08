#!/usr/bin/env python3
"""Step 3: two tests of the virtual-casing routine before its use.

Surface: a toroidal surface without any symmetry (modes below).
(a) External sources only: a straight wire on the z axis (linked current),
    two horizontal rings, a ring that links the tube poloidally and a tilted
    ring off to the side, all outside the surface.  The routine must return
    their Biot-Savart field at interior points.
(b) Internal sources only: a near-horizontal ring along the tube and a small
    tilted ring, both inside.  The routine must return zero inside.
Both use the full formula (n . B term kept, since B . n != 0 here) and print
max |error| / max |B| at interior targets for a ladder of quadrature grids.
"""
import numpy as np

import mfb

# m, n, R cos, R sin, Z cos, Z sin  of  (m theta - n phi)
MODES = [(0, 0, 1.00, 0, 0.00, 0), (1, 0, 0.30, 0.00, 0.02, 0.38),
         (2, 0, 0.05, 0.01, 0.00, -0.03), (1, 2, 0.05, 0.02, 0.01, -0.04),
         (0, 1, 0.04, 0.03, 0.03, 0.05), (1, -1, 0.02, -0.01, 0.00, 0.03),
         (3, 2, 0.008, 0.004, -0.006, 0.01)]


def test_surface(theta, phi, c=1.0):
    """Points and tangents; c < 1 scales toward the m = 0 centre curve."""
    R = Z = Rt = Zt = Rp = Zp = 0.0
    R0 = Z0 = R0p = Z0p = 0.0
    for m, n, rc, rs, zc, zs in MODES:
        a = m*theta - n*phi
        ca, sa = np.cos(a), np.sin(a)
        r, z = rc*ca + rs*sa, zc*ca + zs*sa
        rd, zd = -rc*sa + rs*ca, -zc*sa + zs*ca
        if m == 0:
            R0, Z0, R0p, Z0p = R0 + r, Z0 + z, R0p - n*rd, Z0p - n*zd
        R, Z, Rt, Zt, Rp, Zp = R + r, Z + z, Rt + m*rd, Zt + m*zd, Rp - n*rd, Zp - n*zd
    R, Z = R0 + c*(R - R0), Z0 + c*(Z - Z0)
    Rt, Zt, Rp, Zp = c*Rt, c*Zt, R0p + c*(Rp - R0p), Z0p + c*(Zp - Z0p)
    cp, sp = np.cos(phi), np.sin(phi)
    return (np.stack([R*cp, R*sp, Z], -1), np.stack([Rt*cp, Rt*sp, Zt], -1),
            np.stack([Rp*cp - R*sp, Rp*sp + R*cp, Zp], -1))


def wire(x, current):
    return mfb.toroidal_term(x, current)


EXTERNAL = [(mfb.circle([0, 0, 0.9], [0, 0, 1], 2.0), 2.0e5),
            (mfb.circle([0, 0, -1.0], [0, 0, 1], 1.6), -1.5e5),
            (mfb.circle([1.0*np.cos(0.4), 1.0*np.sin(0.4), 0.0],
                        [-np.sin(0.4), np.cos(0.4), 0.0], 0.8), 3.0e5),
            (mfb.circle([-1.9, 0.6, 0.4], [0.3, 0.7, 0.6], 0.25), 4.0e5)]
WIRE = 1.0e6
INTERNAL = [(mfb.circle([0, 0, 0.02], [0.03, -0.02, 1], 1.0), 2.0e5),
            (mfb.circle([1.05*np.cos(2.0), 1.05*np.sin(2.0), 0.08],
                        [0.4, -0.2, 0.9], 0.06), 5.0e4)]


def field(sources, x, with_wire):
    B = wire(x, WIRE) if with_wire else np.zeros_like(x)
    for nodes, cur in sources:
        B = B + mfb.biot_savart_polygon(nodes, cur, x)
    return B


def targets(n=24):
    rng = np.random.default_rng(1)
    t, p = rng.uniform(0, 2*np.pi, (2, n*n))
    c = rng.uniform(0.0, 0.75, n*n)
    return np.concatenate([test_surface(t, p, cc)[0][None] for cc in (0.5, 0.75)]
                          + [np.array([test_surface(a, b, cc)[0]
                                       for a, b, cc in zip(t, p, c)])[None]], 0).reshape(-1, 3)


def check_truth():
    """Biot-Savart of the ring polygon against the on-axis loop formula."""
    nodes = mfb.circle([0, 0, 0], [0, 0, 1], 1.0, 20000)
    z = np.linspace(-1, 1, 5)
    B = mfb.biot_savart_polygon(nodes, 1.0, np.stack([0*z, 0*z, z], -1))[:, 2]
    exact = mfb.MU0/2/(1 + z*z)**1.5
    return np.abs(B/exact - 1).max()


def main():
    print(f'truth check: 20000-gon ring on axis vs mu0 I R^2/(2 (R^2+z^2)^1.5): '
          f'rel. error {check_truth():.1e} (polygon O(1/N^2))')
    xt = targets()
    Ba = field(EXTERNAL, xt, True)
    Bb_scale = None
    print('ntheta nphi   (a) external reproduced   (b) internal -> 0   (a+b) -> external')
    for nt, npp in ((16, 32), (32, 64), (64, 128), (128, 256), (256, 512)):
        T, P = mfb.torus_grid(1, nt, npp)
        xs, xa, xb = test_surface(T, P)
        nds = mfb.outward_area(xs, xa, xb, nt, npp)
        Fa = field(EXTERNAL, xs, True)
        Fb = field(INTERNAL, xs, False)
        if Bb_scale is None:
            Bb_scale = np.linalg.norm(Fb, axis=-1).max()
        Va = mfb.virtual_casing(xs, nds, Fa, xt, normal=True)
        Vb = mfb.virtual_casing(xs, nds, Fb, xt, normal=True)
        Vab = mfb.virtual_casing(xs, nds, Fa + Fb, xt, normal=True)
        na = np.linalg.norm(Ba, axis=-1).max()
        print(f'{nt:6d} {npp:5d}   {np.linalg.norm(Va - Ba, axis=-1).max()/na:22.2e}'
              f'   {np.linalg.norm(Vb, axis=-1).max()/Bb_scale:17.2e}'
              f'   {np.linalg.norm(Vab - Ba, axis=-1).max()/na:17.2e}', flush=True)
    # sign check: dropping the normal term or flipping n must fail
    Vn = mfb.virtual_casing(xs, -nds, Fa, xt, normal=True)
    print(f'flipped normal gives (a) error {np.linalg.norm(Vn - Ba, axis=-1).max()/na:.2e} '
          f'(must be O(1)); targets {len(xt)}, |B_a| max {na:.3e} T, '
          f'|B_b| max on surface {Bb_scale:.3e} T')


if __name__ == '__main__':
    main()
