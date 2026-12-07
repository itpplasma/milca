#!/usr/bin/env python3
"""Displacement of a candidate vacuum boundary from the coil field alone.

On the candidate surface x(theta, phi) with N = x_theta x x_phi and the coil
field B = B^theta x_theta + B^phi x_phi + (B.N) N/|N|^2, the normal distance w
to the flux surface of the same enclosed flux solves, to first order,

    d_theta(|N| B^theta w) + d_phi(|N| B^phi w) = B.N,
    mean(|N| B^phi w) = 0.

The script solves this by Fourier least squares and, given a reference
surface, compares w with the measured normal distance. Surfaces are npz files
with VMEC-style arrays xm, xn, rc, zs (R = sum rc cos(xm theta - xn phi)).
Needs simsopt for the Biot-Savart field.
"""
import argparse

import numpy as np


def load_surface(path):
    data = np.load(path)
    return {key: data[key] for key in ("xm", "xn", "rc", "zs")}


def geometry(s, theta, phi):
    angle = theta[..., None] * s["xm"] - phi[..., None] * s["xn"]
    c, d = np.cos(angle), np.sin(angle)
    r, z = c @ s["rc"], d @ s["zs"]
    rt, zt = -d @ (s["xm"] * s["rc"]), c @ (s["xm"] * s["zs"])
    rp, zp = d @ (s["xn"] * s["rc"]), -c @ (s["xn"] * s["zs"])
    cp, sp = np.cos(phi), np.sin(phi)
    x = np.stack([r * cp, r * sp, z], -1)
    xt = np.stack([rt * cp, rt * sp, zt], -1)
    xp = np.stack([rp * cp - r * sp, rp * sp + r * cp, zp], -1)
    return x, xt, xp


def linearisation_defect(field, s, nfp, ntheta, nphi, step=1e-6):
    """Relative defect of delta(B.N) = -operator(w) for a finite displacement w along the normal."""
    theta, phi = np.meshgrid(2 * np.pi * np.arange(ntheta) / ntheta,
                             2 * np.pi / nfp * np.arange(nphi) / nphi, indexing="ij")
    m = np.fft.fftfreq(ntheta, 1 / ntheta)[:, None]
    k = nfp * np.fft.fftfreq(nphi, 1 / nphi)[None, :]
    d_theta = lambda f: np.real(np.fft.ifft2(1j * m * np.fft.fft2(f)))
    d_phi = lambda f: np.real(np.fft.ifft2(1j * k * np.fft.fft2(f)))
    x, xt, xp = geometry(s, theta, phi)
    normal = np.cross(xt, xp)
    area = np.linalg.norm(normal, axis=-1)

    def flux(x, xt, xp):
        field.set_points(np.ascontiguousarray(x.reshape(-1, 3)))
        b = field.B().reshape(x.shape)
        return b, (b * np.cross(xt, xp)).sum(-1)

    b, flux0 = flux(x, xt, xp)
    w = step * np.cos(3 * theta - nfp * phi) * (1 + 0.3 * np.sin(theta))
    moved = x + w[..., None] * normal / area[..., None]
    # cylindrical components are periodic over one field period
    cp, sp = np.cos(phi), np.sin(phi)
    r, t, z = moved[..., 0] * cp + moved[..., 1] * sp, -moved[..., 0] * sp + moved[..., 1] * cp, moved[..., 2]
    cart = lambda ar, at, az: np.stack([ar * cp - at * sp, ar * sp + at * cp, az], -1)
    moved_t = cart(d_theta(r), d_theta(t), d_theta(z))
    moved_p = cart(d_phi(r) - t, d_phi(t) + r, d_phi(z))
    change = flux(moved, moved_t, moved_p)[1] - flux0
    gtt, gtp, gpp = (xt * xt).sum(-1), (xt * xp).sum(-1), (xp * xp).sum(-1)
    bt, bp = (b * xt).sum(-1), (b * xp).sum(-1)
    b_theta = (gpp * bt - gtp * bp) / (gtt * gpp - gtp**2)
    b_phi = (gtt * bp - gtp * bt) / (gtt * gpp - gtp**2)
    model = -d_theta(area * b_theta * w) - d_phi(area * b_phi * w)
    return np.abs(change - model).max() / np.abs(change).max()


def estimate(field, s, nfp, ntheta, nphi, mpol, ntor):
    theta, phi = np.meshgrid(2 * np.pi * np.arange(ntheta) / ntheta,
                             2 * np.pi / nfp * np.arange(nphi) / nphi, indexing="ij")
    x, xt, xp = geometry(s, theta, phi)
    normal = np.cross(xt, xp)
    area = np.linalg.norm(normal, axis=-1)
    field.set_points(np.ascontiguousarray(x.reshape(-1, 3)))
    b = field.B().reshape(x.shape)
    flux = (b * normal).sum(-1)
    gtt, gtp, gpp = (xt * xt).sum(-1), (xt * xp).sum(-1), (xp * xp).sum(-1)
    bt, bp = (b * xt).sum(-1), (b * xp).sum(-1)
    b_theta = (gpp * bt - gtp * bp) / (gtt * gpp - gtp**2)
    b_phi = (gtt * bp - gtp * bt) / (gtt * gpp - gtp**2)
    m = np.fft.fftfreq(ntheta, 1 / ntheta)[:, None]
    k = nfp * np.fft.fftfreq(nphi, 1 / nphi)[None, :]

    def operator(v):
        return np.real(np.fft.ifft2(1j * m * np.fft.fft2(area * b_theta * v) + 1j * k * np.fft.fft2(area * b_phi * v)))

    modes = [(mm, kk) for mm in range(-mpol, mpol + 1) for kk in range(-ntor, ntor + 1)]
    basis = [np.exp(1j * (mm * theta - nfp * kk * phi)) for mm, kk in modes]
    matrix = np.stack([(operator(e.real) + 1j * operator(e.imag)).ravel() for e in basis], -1)
    u, sigma, vh = np.linalg.svd(matrix, full_matrices=False)

    def synthesis(c):
        return sum(cj * e for cj, e in zip(c, basis))

    # The last singular vector moves to the neighbouring flux surface; the enclosed flux fixes it.
    w = np.real(synthesis(vh[:-1].conj().T @ ((u[:, :-1].conj().T @ flux.ravel()) / sigma[:-1])))
    shift = synthesis(vh[-1].conj())
    shift = shift.real if np.abs(shift.real).max() > np.abs(shift.imag).max() else shift.imag
    w -= shift * (area * b_phi * w).mean() / (area * b_phi * shift).mean()
    return {"x": x, "unit_normal": normal / area[..., None], "w": w,
            "normal_field": flux / area / np.linalg.norm(b, axis=-1),
            "sigma": sigma / np.sqrt(ntheta * nphi), "theta": theta, "phi": phi}


def distance(x, unit_normal, phi, reference):
    """Signed distance along unit_normal from the points x to the reference surface (Newton)."""
    grid = np.linspace(0, 2 * np.pi, 400, endpoint=False)
    theta = np.empty(x.shape[:2])
    for j in range(x.shape[1]):
        curve = geometry(reference, grid, np.full_like(grid, phi[0, j]))[0]
        theta[:, j] = grid[((x[:, j, None, :] - curve[None]) ** 2).sum(-1).argmin(1)]
    phi, d = phi.copy(), np.zeros(x.shape[:2])
    for _ in range(30):
        xr, xt, xp = geometry(reference, theta, phi)
        defect = xr - x - d[..., None] * unit_normal
        step = np.linalg.solve(np.stack([xt, xp, -unit_normal], -1), -defect[..., None])[..., 0]
        theta, phi, d = theta + step[..., 0], phi + step[..., 1], d + step[..., 2]
    if np.abs(defect).max() > 1e-9:
        raise RuntimeError("distance to the reference surface did not converge")
    return d


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--coils", required=True, help="simsopt BiotSavart JSON")
    parser.add_argument("--reference", help="reference surface (npz)")
    parser.add_argument("--nfp", type=int, required=True)
    parser.add_argument("--grid", type=int, nargs=2, default=(128, 64), metavar=("NTHETA", "NPHI"))
    parser.add_argument("--modes", type=int, nargs=2, default=(20, 14), metavar=("MPOL", "NTOR"))
    parser.add_argument("--output", help="npz with w, distance, normal_field and sigma per candidate")
    parser.add_argument("--check", action="store_true", help="finite-difference check of the linearisation")
    parser.add_argument("candidates", nargs="+")
    args = parser.parse_args()
    from simsopt import load

    field = load(args.coils)
    rms = lambda a: np.sqrt((a**2).mean())
    saved = {}
    for path in args.candidates:
        r = estimate(field, load_surface(path), args.nfp, *args.grid, *args.modes)
        print(path)
        if args.check:
            defect = linearisation_defect(field, load_surface(path), args.nfp, *args.grid)
            print(f"  linearisation defect {defect:.1e}")
        print(f"  |B.n|/|B| rms {rms(r['normal_field']):.2e}; smallest singular values (T) "
              + " ".join(f"{v:.4f}" for v in r["sigma"][-6:]))
        print(f"  estimate: rms {1e3 * rms(r['w']):.3f} mm, max {1e3 * np.abs(r['w']).max():.3f} mm")
        saved[path + ":w"], saved[path + ":normal_field"], saved[path + ":sigma"] = r["w"], r["normal_field"], r["sigma"]
        if args.reference:
            d = distance(r["x"], r["unit_normal"], r["phi"], load_surface(args.reference))
            saved[path + ":distance"] = d
            print(f"  measured: rms {1e3 * rms(d):.3f} mm, max {1e3 * np.abs(d).max():.3f} mm; "
                  f"measured - estimate: rms {1e3 * rms(d - r['w']):.3f} mm")
    if args.output:
        np.savez(args.output, **saved)


if __name__ == "__main__":
    main()
