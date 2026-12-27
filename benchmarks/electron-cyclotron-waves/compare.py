"""Rays of ec_heating against raytrax and the TRAVIS reference that raytrax ships.

uv run --no-project --with RAYTRAX python -I compare.py RAYTRAX EC_HEATING WORK

RAYTRAX is a checkout of github.com/proximafusion/raytrax (MIT) at the commit in README.md,
EC_HEATING the MILCA program and WORK a directory for the equilibria, inputs and outputs.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

import jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
import vmecpp
from raytrax.api import TracerSettings, trace
from raytrax.equilibrium.interpolate import MagneticConfiguration
from raytrax.examples import get_w7x_equilibrium
from raytrax.types import Beam, RadialProfiles
from scipy.io import netcdf_file

NODES = 201


def travis_profile(rho, centre, a, p, q, h, w):
    """Profile of the TRAVIS reference, from integration_tests of raytrax."""
    hole = h * (1 - np.exp(-np.clip(rho**2 / w**2, 0, 40)))
    return centre * (a - h + (1 - a + h) * (1 - rho**p) ** q + hole)


def tokamak():
    """ITER-like tokamak: R0 6.2 m, a 2 m, elongation 1.7, triangularity 0.33, 5.3 T, q 1 to 3.5."""
    ntheta = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    r = 6.2 + 2.0 * np.cos(ntheta + np.arcsin(0.33) * np.sin(ntheta))
    z = 1.7 * 2.0 * np.sin(ntheta)
    mpol = 8
    rbc = [r.mean()] + [2 * np.mean(r * np.cos(m * ntheta)) for m in range(1, mpol)]
    zbs = [0.0] + [2 * np.mean(z * np.sin(m * ntheta)) for m in range(1, mpol)]
    data = {
        "lasym": False, "nfp": 1, "mpol": mpol, "ntor": 0, "ntheta": 0, "nzeta": 1,
        "ns_array": [25, 101], "ftol_array": [1e-10, 1e-13], "niter_array": [4000, 20000],
        "phiedge": -5.3 * np.pi * 2.0 * 3.4 * 0.95, "ncurr": 0, "nstep": 200,
        "pmass_type": "power_series", "am": [8.0e5, -8.0e5], "pres_scale": 1.0, "gamma": 0.0,
        "spres_ped": 1.0, "piota_type": "power_series", "ai": [1.0, -0.7], "delt": 0.7,
        "tcon0": 1.0, "lfreeb": False, "raxis_c": [6.4], "zaxis_s": [0.0],
        "rbc": [{"m": m, "n": 0, "value": float(v)} for m, v in enumerate(rbc)],
        "zbs": [{"m": m, "n": 0, "value": float(v)} for m, v in enumerate(zbs)],
    }
    return vmecpp.run(vmecpp.VmecInput.model_validate_json(json.dumps(data)), verbose=False).wout


def direction(launcher, toroidal, poloidal):
    phi, a, b = np.deg2rad([launcher[1], poloidal, toroidal])
    r, p = -np.cos(a) * np.cos(b), np.cos(a) * np.sin(b)
    return np.array([r * np.cos(phi) - p * np.sin(phi), r * np.sin(phi) + p * np.cos(phi), np.sin(a)])


def cases():
    rho = np.linspace(0, 1, NODES)
    w7x = dict(field=2.52076, launcher=(6.50866, -6.56378, -0.38), toroidal=19.7001, poloidal=15.7)
    ne = travis_profile(rho, 0.75e20, 0.05, 20, 2.8, 0, 0.32)
    te = travis_profile(rho, 5.0e3, 0.03, 4, 2.0, -0.2, 0.5)
    iter_n = 1.02e20 * (0.55 + 0.45 * (1 - rho**2) ** 0.5)
    iter_t = 24.8e3 * (0.05 + 0.95 * (1 - rho**2) ** 1.5)
    port = (6.4848, 0.0, 4.110)
    tok = dict(field=5.3, launcher=port)
    return rho, {
        "W7-X O2": dict(w7x, wout="w7x", f=140e9, mode="O", n=ne, t=te),
        "W7-X O2, 2 keV": dict(w7x, wout="w7x", f=140e9, mode="O", n=ne, t=0.4 * te),
        "W7-X X2, 0.5 keV": dict(w7x, wout="w7x", f=140e9, mode="X", n=0.1 * ne, t=0.1 * te),
        "W7-X X2": dict(w7x, wout="w7x", f=140e9, mode="X", n=0.5 * ne, t=te),
        "W7-X O1, 0.5 keV": dict(w7x, wout="w7x", f=70e9, mode="O", n=0.1 * ne, t=0.1 * te),
        "tokamak O1, upper": dict(tok, wout="tokamak", f=170e9, mode="O", n=iter_n, t=iter_t,
                                  toroidal=20.0, poloidal=-60.0),
        "tokamak O1, 1 keV": dict(tok, wout="tokamak", f=170e9, mode="O", n=0.5 * iter_n,
                                  t=0.04 * iter_t, toroidal=10.0, poloidal=-60.0),
        "tokamak X2, 0.5 keV": dict(tok, wout="tokamak", f=170e9, mode="X", n=0.05 * iter_n,
                                    t=0.02 * iter_t, toroidal=10.0, poloidal=-60.0, field=2.65),
    }


def milca(program, work, name, case):
    values = lambda x: ", ".join(f"{v:.10e}" for v in x)
    stem = work / name.replace(" ", "_").replace(",", "").replace(".", "")
    text = f"""&heating
    equilibrium = '{work / ('wout_' + case['wout'] + '.nc')}'
    ray = '{stem}.ray', mode = '{case['mode']}', axis_field = {case['field']}
    launcher = {values(case['launcher'])}
    toroidal_angle = {case['toroidal']}, poloidal_angle = {case['poloidal']}
    frequency = {case['f']}, tolerance = 1e-8
    density = {values(case['n'])}
    temperature = {values(case['t'])}
/
"""
    stem.with_suffix(".nml").write_text(text)
    start = time.time()
    out = subprocess.run([program, stem.with_suffix(".nml")], capture_output=True, text=True, check=True)
    elapsed = time.time() - start
    stem.with_suffix(".out").write_text(out.stdout)
    get = lambda key: float(next(x for x in out.stdout.splitlines() if x.startswith(key))[len(key):].split()[0])
    return dict(tau=get("optical depth"), absorbed=get("absorbed fraction"), mean=get("mean rho"),
                width=get("width in rho (rms)"), ray=np.loadtxt(f"{stem}.ray"), time=elapsed)


def axis_field(path):
    """|B| on the axis at phi = 0 from the Fourier coefficients of the wout file on the half grid."""
    with netcdf_file(path, mmap=False) as f:
        b, m = np.array(f.variables["bmnc"][:]), np.array(f.variables["xm_nyq"][:])
    return float((1.5 * b[1] - 0.5 * b[2])[m == 0].sum())


def distance(points, line):
    """Largest distance of points from a polyline."""
    a, b = line[:-1], line[1:]
    d = b - a
    keep = np.einsum("ij,ij->i", d, d) > 0
    a, d = a[keep], d[keep]
    s = np.clip(np.einsum("kij,ij->ki", points[:, None] - a, d) / np.einsum("ij,ij->i", d, d), 0, 1)
    e = np.linalg.norm(points[:, None] - a - s[..., None] * d, axis=2).min(axis=1)
    return e.max()


def main():
    checkout, program, work = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    wouts = {"w7x": get_w7x_equilibrium(), "tokamak": tokamak()}
    for name, wout in wouts.items():
        wout.save(work / f"wout_{name}.nc")
    native = {name: axis_field(work / f"wout_{name}.nc") for name in wouts}
    settings = TracerSettings(relative_tolerance=1e-7, absolute_tolerance=1e-9, max_step_size=0.01)
    rho, table = cases()
    print("| case | code | optical depth | absorbed | mean rho | rms width |")
    print("|---|---|---|---|---|---|")
    row = lambda name, code, r: print(
        f"| {name} | {code} | {r['tau']:.4f} | {r['absorbed']:.4f} | {r['mean']:.4f} | {r['width']:.4f} |")
    for name, case in table.items():
        ours = milca(program, work, name, case)
        config = MagneticConfiguration.from_vmec_wout(
            wouts[case["wout"]], magnetic_field_scale=case["field"] / native[case["wout"]])
        profiles = RadialProfiles(rho=jnp.array(rho), electron_density=jnp.array(case["n"] / 1e20),
                                  electron_temperature=jnp.array(case["t"] / 1e3))
        r, phi, z = case["launcher"]
        phi = np.deg2rad(phi)
        beam = Beam(position=jnp.array([r * np.cos(phi), r * np.sin(phi), z]),
                    direction=jnp.array(direction(case["launcher"], case["toroidal"], case["poloidal"])),
                    frequency=jnp.array(case["f"]), mode=case["mode"], power=1.0)
        theirs = trace(config, profiles, beam, settings).trimmed()
        row(name, f"MILCA ({ours['time']:.1f} s)", ours)
        row(name, "raytrax", dict(tau=float(theirs.optical_depth), absorbed=float(theirs.absorbed_power_fraction),
                                  mean=float(theirs.deposition_rho_mean), width=float(theirs.deposition_rho_std)))
        where = np.asarray(theirs.beam_profile.position)
        inside = np.asarray(theirs.beam_profile.normalized_effective_radius) < 0.95
        print(f"distance of the rays {1e3 * distance(where[inside], ours['ray'][:, :3]):.2f} mm")
        if name == "W7-X O2":
            ref = json.loads((checkout / "integration_tests/data/travis_w7x_reference.json").read_text())
            tau, label = np.array(ref["optical_depth"]), np.array(ref["rho"])
            share = -np.diff(np.exp(-tau))
            middle = (label[1:] + label[:-1]) / 2
            mean = (share * middle).sum() / share.sum()
            width = np.sqrt((share * middle**2).sum() / share.sum() - mean**2)
            row(name, "TRAVIS", dict(tau=tau[-1], absorbed=1 - np.exp(-tau[-1]), mean=mean, width=width))
            print(f"distance of the rays {1e3 * distance(np.array(ref['position_m'])[1:-1], ours['ray'][:, :3]):.2f} mm")


main()
