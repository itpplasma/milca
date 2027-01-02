"""A surface of compare.py with yancc (https://github.com/f0uriest/yancc, MIT): fluxes in SI units and time.

python yancc_surface.py CASE ER NTHETA NZETA PITCH SPEED [RTOL]      (wout file in the directory above)
    <j.B> [T A/m^2], <Gamma.grad rho> [m^-3 s^-1], <Q.grad rho> [W/m^3] of electrons and ions,
    time of the first solution with compilation and of a second one
"""
import sys
import time

import jax
import jax.numpy as jnp
import yancc
import yancc._trajectories as trajectories
from compare import CASES, coulomb, me, mp, amu, rho, value_and_slope


def incompressible(part, component, sign):
    """Electric drift with <B^2>, as in compare.py for MILCA and SFINCS"""
    def wind(field, pitchgrid, Erho, v):
        drift = sign * getattr(field, component) / field.B2mag_fsa / field.sqrtg * (-Erho)
        return part(field, pitchgrid, jnp.zeros_like(Erho), v) + drift
    return wind


trajectories.sfincs_w_theta = incompressible(trajectories.sfincs_w_theta, "B_sub_z", 1)
trajectories.sfincs_w_zeta = incompressible(trajectories.sfincs_w_zeta, "B_sub_t", -1)
with_field = trajectories.sfincs_w_pitch
trajectories.sfincs_w_pitch = lambda field, grid, Erho, v: with_field(field, grid, jnp.zeros_like(Erho), v)
trajectories.sfincs_w_speed = lambda field, grid, Erho, x: jnp.zeros(
    (*x.shape, grid.nalpha, field.ntheta, field.nzeta))

case, potential = sys.argv[1], float(sys.argv[2])
nt, nz, na, nx = map(int, sys.argv[3:7])
rtol = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-6
density, temperature, equilibrium, _ = CASES[case]
(n, dn), (t, dt) = value_and_slope(density), value_and_slope(temperature)
field = yancc.Field.from_vmec(f"../{equilibrium}", rho, nt, nz)
species = [yancc.LocalMaxwellian(yancc.species.Species(mass / mp, charge), temperature=1e3 * t, density=1e20 * n,
                                 dTdrho=1e3 * dt, dndrho=1e20 * dn) for mass, charge in ((me, -1), (2.014 * amu, 1))]
for turn in ("first", "second"):
    start = time.perf_counter()
    solution, info = yancc.solve_dke(field, yancc.UniformPitchAngleGrid(na), yancc.MaxwellSpeedGrid(nx), species,
                                     Erho=-2e3 * rho * potential, coulomb_log=coulomb, rtol=rtol)
    values = [solution.get(k) for k in ("<J||B>", "<particle_flux>", "<heat_flux>")]
    jax.block_until_ready(values)
    print(turn, f"{time.perf_counter() - start:.1f} s", {k: float(info[k]) for k in ("nmv", "niter", "res") if k in info})
memory = jax.devices()[0].memory_stats() or {}
print(jax.devices()[0], f"peak {memory.get('peak_bytes_in_use', 0) / 1e9:.1f} GB")
print(case, nt, nz, na, nx, *(f"{float(x):.5e}" for v in values for x in jnp.ravel(v)))
