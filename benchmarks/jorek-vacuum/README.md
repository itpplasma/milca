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
- `build.sh`, `build.sbatch`: `jorek_model199_n3` (once) and `jorek_vacuum` on
  sCluster (copied to `~/jorek-20261220/vacuum/`, the build clones MILCA).
- `run.sh CASE...`, `run.sbatch`: `fixed`, `nowall` and wall radii. Each case
  prints `GAMMA case value`, the amplitude growth rate of the $n = 1$ magnetic
  energy while it lies between $10^{-18}$ and $10^{-11}$, in JOREK time units
  $\sqrt{\mu_0\rho_0}$.
- `fig2.sbatch`: $\eta$ = 1e-5, 1e-6, 1e-7 and walls $r_w$ from 1.01 to 4
  with the `tear_circ_199` profiles. `EQ="F0=6.2"` sets the toroidal field of
  JOREK's free-boundary tearing case (`namelist/model600/intear_freebnd`),
  which puts $q = 2$ at $r = 0.88$, close enough to the wall for a 44 %
  effect. The gate compares $\gamma(r_w)/\gamma(r_w = 4)$ with the
  cylindrical $\Delta'$ prediction of `jorek_tearing_dprime F0=6.2` (MILCA
  build, under a second), tabulated in
  [jorek-vacuum-response.md](../../docs/jorek-vacuum-response.md#tearing-oracle-for-gate-1).
  Fig. 2 of Hoelzl et al. 2012 ([`h12_fig2.dat`](h12_fig2.dat), read off the
  figure, profiles not published) is a secondary check of the ratios.

JOREK 963d5790a crashes in its ideal-wall branch (`resistive_wall = .f.`), which zeroes `response_m_e` and `response_m_j` without allocating them. `run.sh` uses the resistive branch with zero wall resistivity, which gives the same matrices.

JOREK rejects `n_w = 0` (`MPI_Type_create_subarray` with a zero size) and
corrupts its heap with `npot_w = 0` (`reconstruct_triangle_potentials` writes
element `npot_w`). The generator therefore writes 64 inert wall modes and one
wall potential by default.

```
sbatch build.sbatch
sbatch --dependency=afterok:BUILD run.sbatch fixed nowall 1.02 1.05 1.1 1.2 1.5 2 3
sbatch --dependency=afterok:BUILD fig2.sbatch
sbatch --export=ALL,EQ=F0=6.2 --dependency=afterok:BUILD fig2.sbatch
```
