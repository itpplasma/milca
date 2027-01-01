"""Several passes: the measured absorption of W7-X, and raytrax on every pass of ec_heating.

uv run --no-project --with RAYTRAX python -I passes.py EC_HEATING WORK

WORK holds the equilibrium wout_w7x.nc of compare.py.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

RHO = np.linspace(0, 1, 101)
# Central density [m^-3] and temperature [eV] and the absorbed fraction from three sniffer probes,
# Wolf et al. 2019, section 4, discharge 20171115.039. The density of the second state is only
# known to lie above the cut-off of the X mode, 1.2e20.
STATES = [
    ("pellets", 1.5e20, 2200.0, (0.70, 0.80)),
    ("after, 1.2e20", 1.2e20, 2900.0, (0.90, 0.90)),
    ("after, 1.5e20", 1.5e20, 2900.0, (0.90, 0.90)),
]
SHAPES = {
    "flat density": (1 - 0.95 * RHO**8, 0.03 + 0.97 * (1 - RHO**2) ** 1.5),
    "peaked density": (0.05 + 0.95 * (1 - RHO**2), 0.03 + 0.97 * (1 - RHO**2) ** 1.5),
    "peaked density, broad temperature": (0.05 + 0.95 * (1 - RHO**2), 0.03 + 0.97 * (1 - RHO**2)),
}


def run(program, work, name, mode, n, t, keep=".true.", rings=3, loss=0.02, distance=0.15, passes=3):
    values = lambda x: ", ".join(f"{v:.8e}" for v in x)
    path = work / f"{name}.nml"
    path.write_text(f"""&heating
    equilibrium = '{work / 'wout_w7x.nc'}', branches = '{work / name}.branches'
    mode = '{mode}', axis_field = 2.52076, frequency = 140e9, tolerance = 1e-7
    launcher = 6.50866, -6.56378, -0.38, toroidal_angle = 19.7001, poloidal_angle = 15.7
    radius = {0.03 if rings > 1 else 0}, focus = 1.0, rings = {rings}, spokes = 8
    passes = {passes}, wall_distance = {distance}, wall_loss = {loss}, wall_resistivity = 1e-7
    keep_mode = {keep}, smallest = 1e-3
    density = {values(n)}
    temperature = {values(t)}
/
""")
    out = subprocess.run([program, path], capture_output=True, text=True, check=True).stdout
    path.with_suffix(".out").write_text(out)
    rows = out.splitlines()
    start = next(i for i, r in enumerate(rows) if r.startswith("# pass"))
    absorbed = [float(r.split()[1]) for r in rows[start + 1 : start + 1 + passes]]
    get = lambda key: [float(v) for v in next(r for r in rows if r.startswith(key))[len(key):].split()]
    return dict(absorbed=absorbed, tau=get("optical depth")[0], left=get("left after the passes")[0],
                total=get("absorbed in all")[0], error=get("absorbed in all")[1])


def experiment(program, work):
    print("| State | Profiles | tau of the central ray | 3 passes through the centre | passes 1, 2, 3 | sum, mode kept "
          "| sum, smooth wall | measured |")
    print("|---|---|---|---|---|---|---|---|")
    for state, n0, t0, measured in STATES:
        for shape, (n, t) in SHAPES.items():
            kept = run(program, work, "kept", "O", n0 * n, t0 * t)
            smooth = run(program, work, "smooth", "O", n0 * n, t0 * t, keep=".false.")
            print(f"| {state}, {t0/1e3} keV | {shape} | {kept['tau']:.3f} | {1 - np.exp(-3 * kept['tau']):.3f} | "
                  + ", ".join(f"{a:.3f}" for a in kept["absorbed"])
                  + f" | {sum(kept['absorbed']):.3f} | {sum(smooth['absorbed']):.3f} | {measured[0]:.2f} to {measured[1]:.2f} |")


def codes(program, work):
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from raytrax.api import TracerSettings, trace
    from raytrax.equilibrium.interpolate import MagneticConfiguration
    from raytrax.types import Beam, RadialProfiles
    import vmecpp

    wout = vmecpp.VmecWOut.from_wout_file(work / "wout_w7x.nc")
    n, t = SHAPES["flat density"]
    n, t = 0.5e20 * n, 1500.0 * t
    ours = run(program, work, "branches", "O", n, t, keep=".false.", rings=1, loss=0.0, passes=3)
    magnetic = MagneticConfiguration.from_vmec_wout(wout, magnetic_field_scale=2.52076 / axis_field(work))
    profiles = RadialProfiles(rho=jnp.array(RHO), electron_density=jnp.array(n / 1e20),
                              electron_temperature=jnp.array(t / 1e3))
    settings = TracerSettings(relative_tolerance=1e-7, absolute_tolerance=1e-9, max_step_size=0.01)
    print("\n| Pass | Mode | Power before | tau MILCA | tau raytrax |")
    print("|---|---|---|---|---|")
    for row in np.atleast_2d(np.loadtxt(work / "branches.branches")):
        beam = Beam(position=jnp.array(row[4:7]), direction=jnp.array(row[7:10]), frequency=jnp.array(140e9),
                    mode="OX"[int(row[1]) - 1], power=1.0)
        other = trace(magnetic, profiles, beam, settings)
        print(f"| {int(row[0])} | {'OX'[int(row[1]) - 1]} | {row[2]:.4f} | {row[3]:.4f} | {float(other.optical_depth):.4f} |")
    print(ours)


def axis_field(work):
    from scipy.io import netcdf_file

    with netcdf_file(work / "wout_w7x.nc", mmap=False) as f:
        b, m = np.array(f.variables["bmnc"][:]), np.array(f.variables["xm_nyq"][:])
    return float((1.5 * b[1] - 0.5 * b[2])[m == 0].sum())


if __name__ == "__main__":
    program, work = sys.argv[1], Path(sys.argv[2])
    experiment(program, work)
    if "--codes" in sys.argv:
        codes(program, work)
