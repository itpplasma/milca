# Fast ions in the gyrokinetics of field lines against other codes and published runs

Equations and results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#fast-ions).

| File | Content | Source |
|---|---|---|
| `cases.py` | the local plasmas, as input of `fast_ion_cases.f90`, CGYRO, GS2 and GX | parameters of the papers below |
| `fast_ion_cases.f90` | growth rates, frequencies and fluxes of MILCA | |
| `gene.csv` | growth rates and nonlinear heat fluxes of GENE for JET 73224 | Figures 1, 4, 5 of Di Siena et al., [Nucl. Fusion 58, 054002 (2018)](https://doi.org/10.1088/1741-4326/aaaf26), read from the vector graphics by `digitise.py` |
| `alphas.csv` | growth rates of GS2 with slowing-down alpha particles | Figure 1 of Wilkie et al., [J. Plasma Phys. 81, 905810306 (2015)](https://arxiv.org/abs/1408.4967), read in the same way |
| `compare.py` | tables of the documentation | |
| `nonlinear.py` | saturated heat fluxes of GX against the quasilinear rule | |
| `results/` | output of GS2 in `gs2.csv`, of CGYRO in `cgyro.csv`, of GX in `gx_nonlinear.csv`, and one file of MILCA per set of `cases.py` | |

Reading error of `gene.csv`: 1e-4 c_s/a. The curve that the paper shows twice, in figures 1a and 4b, agrees within 7e-4.

| Code | Version | Licence | Use |
|---|---|---|---|
| CGYRO | GACODE 3d6931b | GPL-3.0 | run only |
| GS2 | 8.2.1, 4d8c94b | MIT | run only |
| GX | 3865a53 | MIT | run only |

```sh
ninja -C build benchmark_fast_ions
python benchmarks/fast-ions/cases.py helium milca helium.nml
build/benchmark_fast_ions helium.nml > benchmarks/fast-ions/results/helium.csv
python benchmarks/fast-ions/cases.py helium cgyro cg/helium N_XI=72 N_RADIAL=12 N_ENERGY=16 FREQ_TOL=0.00003 MAX_TIME=300
python benchmarks/fast-ions/cases.py born gs2 gs/born ntheta=64 nstep=12000
python benchmarks/fast-ions/cases.py fields gs2 gs/fields ntheta=64 negrid=32 nstep=12000
python benchmarks/fast-ions/compare.py collect gs2 gs > benchmarks/fast-ions/results/gs2.csv
python benchmarks/fast-ions/compare.py collect cgyro cg > benchmarks/fast-ions/results/cgyro.csv
python benchmarks/fast-ions/compare.py codes
python benchmarks/fast-ions/compare.py gene
python benchmarks/fast-ions/cases.py transport gx gx nx=120 ny=80 t_max=300
python benchmarks/fast-ions/nonlinear.py collect gx > benchmarks/fast-ions/results/gx_nonlinear.csv
python benchmarks/fast-ions/nonlinear.py compare
```

`helium` takes 6 minutes on 24 cores, `transport` 12 minutes.

- Rows `steps` of `gs2.csv` change one setting of the input, 5, 9 and 13 turns of the line are `nperiod` = 3, 5 and 7.
- GS2 takes `beta` with the vacuum field at the centre. The magnetic cases have no pressure in the line (`beta_prime_input=0`), no fluctuation of `|B|` in either code.
- `collect cgyro` keeps a run only if the growth rate of its last ten rows varies by less than 0.2 %. The magnetic cases with helium 3 settle slowly and are in the documentation with their spread. Rows `xi` change the number of pitch angles at 9 `T_e`.
- `N_FIELD=3` in the magnetic cases of CGYRO contains the fluctuation of `|B|`. MILCA takes the curvature drift in place of the grad-B drift instead.
- GX runs of `cases.py transport gx` with `nx=120 ny=80 t_max=300`, the finer grid with `nx=160 ny=96 t_max=250`. GX leaves out the fluctuation of `|B|` and keeps the grad-B drift. The fluxes of the rule with this drift come from `fast_ion_cases` built without the line of `gk_line_setup` that sets `gradb` to the curvature.
- CGYRO counts frequencies with the opposite sign. GS2 takes speeds over `(2 T_e/m_D)^(1/2)`, so that its `k_y` and frequencies are those of MILCA times and over `2^(1/2)`.
- GS2 reads a namelist only if its name stands alone on the line, and runs with its default values otherwise.
- In GS2 the two cases with 20 % alpha particles do not settle: an electron mode grows nearly as fast, in MILCA 0.103 at a frequency of -0.079. `compare.py` leaves them out.
