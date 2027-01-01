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
