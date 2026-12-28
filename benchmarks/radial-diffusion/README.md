# Radial diffusion of colliding orbits against drift kinetics

Results and their discussion: [docs/wall-loads.md](../../docs/wall-loads.md#radial-diffusion-by-collisions).

| File | Content |
|---|---|
| `compare.py` | field, wall and births from a VMEC file by [vmec_grid.py](../vmec_grid.py), \|B\| in Boozer angles, list of cases |
| `radial_diffusion.f90` | variance of the flux label of deuterons followed by `mc_run`, and `mono_coefficients_3d` on the same surface, target `benchmark_radial_diffusion` |
| `diffusion.csv` | result, wall time on 24 cores |

The equilibrium is that of [alpha-loss](../alpha-loss/README.md), NCSX without pressure and current. Column `s` is the toroidal flux of the births over that of the edge,
`nu_1_m` and `omega_e_1_m` the pitch-angle scattering frequency and the electric drift frequency over the speed, `D` the diffusion coefficient of `s` over the speed.

```sh
cmake --build ../../build --target benchmark_radial_diffusion
python3 compare.py ../../build wout_ncsx.nc work > diffusion.csv
```
