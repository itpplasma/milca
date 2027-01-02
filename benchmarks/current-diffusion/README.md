# Current diffusion against TORAX

Result: [docs/current-diffusion.md](../../docs/current-diffusion.md#comparison-with-torax).

```sh
nested_equilibrium --config equilibrium.nml                       # wout_start.nc
python -I torax_case.py wout_start.nc PATH/current_diffusion .    # torax.csv, held-current.nml, held-voltage.nml
```

| Code | Version | Licence |
|---|---|---|
| TORAX | v2.0.0, https://github.com/google-deepmind/torax, commit fcd40a629d77de5472f166f025d68e49f8c8c483 | Apache 2.0 |

The test `current_diffusion_torax` repeats the side of MILCA with the two inputs of the finest grid.

## Relaxation in W7-X

Result: [docs/current-diffusion.md](../../docs/current-diffusion.md#relaxation-in-w7-x). Measured and published values are in the script. The equilibrium is
`examples/nested-equilibrium/spline-fourier-w7x-standard.nml` with the additional entry `wout_file = 'wout_w7x.nc'` (30 s on 16 cores). A finer one (degree 4, 12 elements,
10 harmonics) changes the times by 0.5 %.

```sh
python3 w7x_relaxation.py wout_w7x.nc PATH/current_diffusion .    # w7x_relaxation.csv
```
