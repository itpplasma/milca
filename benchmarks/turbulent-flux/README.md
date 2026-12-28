# Turbulent fluxes from linear modes against published nonlinear runs

Rule and results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#turbulent-fluxes).

| File | Content | Source |
|---|---|---|
| `cgyro.csv` | parameters and fluxes of 43 nonlinear CGYRO runs with kinetic electrons, collisions and three isotopes | Dudding et al., [Zenodo 14505760](https://zenodo.org/records/14505760), CC BY 4.0 |
| `stella.csv` | ion and electron heat fluxes of nonlinear stella runs of the Cyclone tokamak, AUG, TJ-II, LHD, NCSX and W7-X | Figures 21 and 22 of [arXiv:2404.09929](https://arxiv.org/abs/2404.09929), read from the vector graphics by `digitise.py` |
| `electron_scale.csv` | electron heat flux of runs at the electron scale over `n_e T_e^2.5 m_e^0.5/(e B a)^2`: `Nevins s` with kinetic ions at magnetic shear `s`, `Waltz` at `m_i/m_e = 900`, `W7-X a/L_T eta` | Table III of [Nevins et al. 2006](https://w3.pppl.gov/~hammett/gyrofluid/papers/2006/Nevins-ETG-Benchmark.pdf), times `(a/L_T)^2`, Table IV of [Waltz et al. 2007](https://www.osti.gov/pages/servlets/purl/1564633), times `a/L_T`, fit (1), (B1) of [Farcaş et al.](https://arxiv.org/abs/2511.04567) at `rho = 0.7` |
| `turbulent_flux_runs.f90` | the same runs with `milca_gk_turbulent_flux` | |

Reading error of `stella.csv`: 0.01 in the gradients and 0.5 % of the axis in the fluxes.

Equilibria: W7-X `wout_w7x_standardConfig.nc` of [SFINCS](https://github.com/landreman/sfincs) (BSD-2), NCSX `wout_li383_1.4m.nc` of
[booz_xform](https://github.com/hiddenSymmetries/booz_xform) (BSD-2). The nonlinear runs use other files of the same configurations.

```sh
ninja -C build benchmark_turbulent_flux
build/benchmark_turbulent_flux cgyro benchmarks/turbulent-flux/cgyro.csv > cgyro.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/stella.csv CBC > cbc.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/stella.csv W7-X wout_w7x_standardConfig.nc 0.5387892 142.7 > w7x.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/stella.csv NCSX wout_li383_1.4m.nc 0.3257592 98.7 > ncsx.out
build/benchmark_turbulent_flux electron benchmarks/turbulent-flux/electron_scale.csv wout_w7x_standardConfig.nc 0.5387892 142.7 > etg.out
python benchmarks/turbulent-flux/compare.py cgyro.out cbc.out w7x.out ncsx.out etg.out
```

About 3 processor minutes per case. `compare.py` prints the table of the documentation, without values below 0.3.
