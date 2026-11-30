# Saturated Hasegawa-Wakatani benchmark

The original Hasegawa-Wakatani model ([docs/drift-turbulence.md](../../docs/drift-turbulence.md),
stage HW) on the doubly periodic box of side \(2\pi/0.15\) with
\(\kappa = 1\), adiabaticity \(\alpha\) and hyperviscous damping \(d\,k^{2p}\).
Lengths are in \(\rho_s\), time in \(L_n/c_s\), and the particle flux
\(\Gamma_n = -\langle n\,\partial_y\phi\rangle\) in \(n_0 c_s (\rho_s/L_n)^2\).

## Comparison quantity

The time mean of \(\Gamma_n\) over the saturated state, against the hw2d
values at \(\alpha = 0.1, 0.5, 1, 2, 5\) in `reference.json`. MILCA errors are
standard errors of the time mean from the autocorrelation time of the flux
series, statistical intervals rather than enclosures. The hw2d bars are the
standard deviation of the flux in time, a different quantity. The hw2d README
quotes \(d = 5\times10^{-8}\) in its text and \(5\times10^{-9}\) in its table.

The saturated flux depends on the damping. A damping too weak for the grid
(\(128^2\) with \(d = 5\times10^{-8}\), \(256^2\) with \(d = 5\times10^{-9}\))
lowers the flux by a factor of two to four, for an undiagnosed cause. Among
resolved cases the choice of \(d\) and \(p\) moves the flux by 15 to 20 %,
comparable to the spread between published codes. The modified model
saturates with most of the kinetic energy in the zonal flow and a far smaller
flux than the original model.

## Inputs

- `cases.tsv`: one case per line (adiabaticity, drive, dissipation, order
  \(p\), modified or original model, grid, time step, end of run, start of the
  average, sampling, seed, threads).
- `scan.sbatch`: one case per Slurm array task, with `HW_ROOT` holding
  `cases.tsv` and the executable `hasegawa_wakatani`.
- `reference.json`: published values with their location and read status.

```sh
HW_ROOT=$run sbatch -c THREADS --array=IDS scan.sbatch   # one array per thread count
```

## Acceptance tests

`hasegawa_wakatani_benchmark_flux` (label `slow`) runs the \(128^2\) case
with \(d = 10^{-5}\), \(p = 3\), \(\alpha = 1\) to \(t = 1000\) with seed 1
and requires

- the flux within 0.04 of 0.668, the mean of this case over seeds 1 to 12
  (five seed standard deviations, below 10 % of the flux),
- a standard error below 5 % of the flux,
- the mean energy balance within 1 % of the flux,
- the flux balanced by the resistive sink within 10 % and the hyperviscous
  sink below 10 % of the flux, as Numata et al. state for the saturated state,
- a zonal share of the kinetic energy below 0.2.

The band covers changes of seed, thread count and compiler, which change the
chaotic trajectory. The test checks this resolution and damping, not the
converged flux.

Two variants must be rejected. `hasegawa_wakatani_benchmark_zonal_mutant`
runs the modified model. `hasegawa_wakatani_benchmark_coupling_mutant` runs
\(\alpha = 1.2\), a 20 % error in the parallel coupling, which only the flux
band rejects.

```sh
ctest --test-dir build -L slow -R '^hasegawa_wakatani_benchmark_'
```

## Sources

- R. Greif, HW2D, J. Open Source Softw. 8, 5959 (2023): values from the
  repository README at commit `623841f1`. The refereed text holds no numbers.
- R. Numata, R. Ball, R. L. Dewar, Phys. Plasmas 14, 102312 (2007): model,
  dispersion relation and the statements on the saturated state. It tabulates
  no flux.
- S. J. Camargo, D. Biskamp, B. D. Scott, Phys. Plasmas 2, 48 (1995):
  \(\Gamma_n = 0.73\) at \(\alpha = 1\), quoted from the hw2d README and not
  checked against the paper.
