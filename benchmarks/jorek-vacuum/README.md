# JOREK free boundary on MILCA's vacuum response

Gates 1 and 3 of [jorek-vacuum-response.md](../../docs/jorek-vacuum-response.md):
JOREK ([iterorganization/JOREK](https://github.com/iterorganization/JOREK) at
963d5790a, LGPL-3.0) reads `starwall-response.dat` written by MILCA's
`jorek_vacuum` and runs the 2/1 tearing mode of its `tear_circ_199` case
(model 199, circular plasma, $R_0 = 10$, $a = 1$, 16 boundary elements) with
the $n = 1$ boundary free. As an ideal wall approaches the boundary, the growth
rate tends to the fixed-boundary one.

- `build_generator.sh MILCA_DIR OUT [FC] [LAPACK]`: `jorek_vacuum` from MILCA
  and FortFEM and FortNum at MILCA's pins, without the MILCA build.
- `build.sh`, `build.sbatch`: `jorek_model199_n3` and `jorek_vacuum` on sCluster
  (copied to `~/jorek-20261220/vacuum/`, the build clones MILCA).
- `run.sh CASE...`, `run.sbatch`: `fixed`, `nowall0` (`n_w = 0`), `nowall`
  and wall radii, each with `growth_rates.dat` of JOREK's `extract_live_data.sh`.

```
sbatch build.sbatch
sbatch --dependency=afterok:BUILD run.sbatch fixed nowall0 nowall 1.02 1.05 1.1 1.2 1.5 2 3
```
