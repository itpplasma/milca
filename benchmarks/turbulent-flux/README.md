# Turbulent fluxes from linear modes against published nonlinear runs

Rule and results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#turbulent-fluxes).

| File | Content | Source |
|---|---|---|
| `cgyro.csv` | parameters and fluxes of 43 nonlinear CGYRO runs with kinetic electrons, collisions and three isotopes | Dudding et al., [Zenodo 14505760](https://zenodo.org/records/14505760), CC BY 4.0 |
| `stella.csv` | ion and electron heat fluxes of nonlinear stella runs of the Cyclone tokamak, AUG, TJ-II, LHD, NCSX and W7-X | Figures 21 and 22 of [arXiv:2404.09929](https://arxiv.org/abs/2404.09929), read from the vector graphics by `digitise.py` |
| `electron_scale.csv` | electron heat flux of runs at the electron scale over `n_e T_e^2.5 m_e^0.5/(e B a)^2`: `Nevins s` with kinetic ions at magnetic shear `s`, `Waltz` at `m_i/m_e = 900`, `W7-X a/L_T eta` | Table III of [Nevins et al. 2006](https://w3.pppl.gov/~hammett/gyrofluid/papers/2006/Nevins-ETG-Benchmark.pdf), times `(a/L_T)^2`, Table IV of [Waltz et al. 2007](https://www.osti.gov/pages/servlets/purl/1564633), times `a/L_T`, fit (1), (B1) of [Farcaş et al.](https://arxiv.org/abs/2511.04567) at `rho = 0.7` |
| `turbulent_flux_runs.f90` | the same runs with `milca_gk_turbulent_flux`, or their field lines as input of `line_modes.f90` | |
| `line_cases.py` | field lines and heat fluxes of nonlinear GX runs with Boltzmann electrons, 800 in each of five classes of stellarators | Landreman et al. 2025, [Zenodo 14867777](https://zenodo.org/records/14867777), CC BY 4.0 |
| `line_modes.f90` | all linear modes of such lines: growth rate, frequency, fluxes and averages over the mode | |
| `saturation.py` | rules for stellarators against the GX and stella runs, each set with the constant of the others | |
| `gx_kinetic.csv` | mean heat fluxes of the runs of `gx_kinetic.py` that are finished, with their statistical error, Boltzmann electrons (`adiabatic`) only | |
| `gx_kinetic.py` | inputs of nonlinear GX runs with kinetic and Boltzmann electrons on five configurations without part in the choice of (I9) and on W7-X, also run by stella, and their mean fluxes in the format of `stella.csv` | `calculations/20210721-02-simple_for_precise_QS_configs_figure6a/vmec/` of [Zenodo 5645413](https://doi.org/10.5281/zenodo.5645413): `HSX_QHS_vacuum_ns201`, `cfqs_2b40`, `new_QA`, `new_QH`, `n3are_R7.75B5.7` (ARIES-CS), `W7-X_standard_configuration` |
| `channel_fluxes.py` | fluxes at the measured gradients of nine discharges against the power balance | two DIII-D discharges of [GACODE](https://github.com/gafusion/gacode), ITPA profile database as in [profile-transport](../profile-transport/README.md) |
| `tglf.py` | the same plasmas and the CGYRO runs with TGLF | GACODE, commit 3d6931b0c2c7e6e92f848e31f482fdbc6fa4925e, GPL-3.0, run only |

Reading error of `stella.csv`: 0.01 in the gradients and 0.5 % of the axis in the fluxes.

Equilibria at `r/a = 0.7`. The rotational transform and the shear have to agree with Table 1 of arXiv:2404.09929. A file of the same configuration is not enough: `wout_li383_1.4m.nc` has
a shear of -0.54 in place of -0.70.

| Device | File | `iota`, shear, paper in brackets | MINOR_RADIUS LENGTH POINTS |
|---|---|---|---|
| W7-X | `W7-X/Standard/wout.nc` of [vmec_equilibria](https://github.com/landreman/vmec_equilibria) | 0.894, -0.127 (0.894, -0.127) | 0.5127 151 196 |
| NCSX | `NCSX/fixed_boundary_from_free_boundary` of the same source, solved by VMEC++ with `PRES_SCALE = 0` | 0.541, -0.701 (0.541, -0.703) | 0.3226 104 160 |
| TJ-II | `TJ-II/100_44_64_0` of the same source | -1.592, -0.057 (-1.592, -0.057) | 0.1926 77 256 |
| LHD | `deck(shape_of("II", 1), 0)` of [lhd_vmecpp.py](../stellarator-stability/lhd_vmecpp.py), three grids, solved by VMEC++ | -0.623, -1.137 (-0.628, -1.230) | 0.5748 131 400 |

The lines of LHD deviate from the runs by 8 % in the shear. ASDEX Upgrade has no open equilibrium and is left out.

```sh
ninja -C build benchmark_turbulent_flux
build/benchmark_turbulent_flux cgyro benchmarks/turbulent-flux/cgyro.csv > cgyro.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/stella.csv CBC > cbc.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/stella.csv W7-X wout.nc 0.5127 151 > w7x.out
build/benchmark_turbulent_flux stella benchmarks/turbulent-flux/gx_kinetic.csv HSX wout_HSX.nc 0.1215077 117.979 > hsx.out   # ARIES-CS 1.7044262 96.4227, CFQS 0.2298056 150.836, QA 0.1683121 179.827, QH 0.1246495 80.8492
build/benchmark_turbulent_flux electron benchmarks/turbulent-flux/electron_scale.csv wout_w7x_standardConfig.nc 0.5387892 142.7 > etg.out
python benchmarks/turbulent-flux/compare.py cgyro.out cbc.out w7x.out etg.out
```

About 4 processor minutes per case. `compare.py` prints the table of the documentation, without values below 0.3.

Discharges against the power balance, 1.5 processor hours per surface for MILCA and seconds for TGLF:

```sh
python benchmarks/turbulent-flux/channel_fluxes.py decks GACODE DATABASE > all.nml
build/benchmark_fast_ions all.nml > milca.csv
python benchmarks/turbulent-flux/tglf.py decks all.nml sat2 2
for c in $(ls sat2); do tglf -e $c -p sat2; done
python benchmarks/turbulent-flux/tglf.py collect sat2 > tglf-sat2.csv
python benchmarks/turbulent-flux/channel_fluxes.py compare GACODE DATABASE milca.csv tglf-sat2.csv
```

Modes of many lines and comparison of rules, about 2 processor minutes per line with Boltzmann electrons:

```sh
ninja -C build benchmark_line_modes
build/benchmark_turbulent_flux cases ncsx.bin stella benchmarks/turbulent-flux/stella.csv NCSX wout_ncsx.nc 0.3226 104 160
uv run --no-project --with numpy,h5py python -I benchmarks/turbulent-flux/line_cases.py DATA.h5 gx.bin gx.csv 400
build/benchmark_line_modes gx.bin FIRST 4000 STRIDE | gzip > gx-FIRST.csv.gz
uv run --no-project --with numpy,scipy,scikit-learn python -I benchmarks/turbulent-flux/saturation.py gx.csv gx.bin 'gx-*.csv.gz' \
    NCSX ncsx.bin 'ncsx-*.csv.gz' TJ-II tjii.bin 'tjii-*.csv.gz' LHD lhd.bin 'lhd-*.csv.gz' W7-X w7x.bin 'w7x-*.csv.gz'
```

The documentation uses all 4000 GX runs.
