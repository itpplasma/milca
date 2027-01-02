# Nonlinear Cyclone case against GX

Results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#nonlinear-flux-tube-card).

| File | Content |
|---|---|
| `cyclone.nml`, `cyclone_gx.in` | the case for `gk_tube_turb` and for GX, the latter from `benchmarks/nonlinear/cyclone` of [GX](https://bitbucket.org/gyrokinetics/gx) 3865a53 (MIT) with the geometry file `test/data/gk-cbc/cbc24.eik.out` |
| `cyclone.sbatch` | three random initial states at 8 x 4, 8 x 8 and 16 x 8 velocities with both codes on one card |
| `heat_flux.py`, `heat_flux.csv` | mean heat flux, its standard error and the free-energy account of each run |
| `small.in`, `gx_init.py`, `same_state.sh`, `compare.py` | both codes from one initial state of finite amplitude with fixed steps, mode by mode, with Boltzmann or kinetic electrons: `bash same_state.sh REPOSITORY BUILD_FOLDER GX PYTHON electrons "8 4" "16 8" "16 16"`. Through saturation: `DAMP=0.1 DT=0.02 END=60 bash same_state.sh ... ions "16 16"` and `DAMP=0.1 DT=0.005 END=20 MASS=0.01 NUS=0.01,0.05 bash same_state.sh ... electrons "16 16"` |
| `seeds.sh` | the small case with collisions: 64 x 32 x 24 points, `y0 = 14.1`, 8 x 8 velocities, `nu = 0.05`, `t = 600`, many initial states in both codes. `NU=0.0 GRID="16 8"` of the environment: without collisions, other velocities |
| `growth.sbatch`, `growth.py`, `growth.csv` | its growth rate and frequency per `k_y` without the bracket at five velocity grids |
| `growth_nu005.csv`, `collisions.sbatch` | the same with `nu = 0.05` (`growth.sbatch ... 0.05 "8 4" "8 8" "16 8" "16 16"`), and the nonlinear case with it to `t = 3000` at 16 x 8 velocities |

Settings of both codes at 8 x 4 velocities. The two perpendicular discretisations differ and agree only in the limit of many velocities:

| Setting | MILCA | GX |
|---|---|---|
| points in x, y, along the line | 192, 64, 24 | same |
| parallel velocity | 8 Gauss-Hermite nodes | 8 Hermite moments: the same polynomials |
| perpendicular velocity | 4 Gauss-Laguerre nodes in `mu B_min`, the same `mu` at every point of the line | 4 Laguerre moments in `mu B(z)`: other functions |
| box | `y0 = 28.2`, linked by twist and shift | same |
| `a/L_T`, `a/L_n`, `T_i/T_e` | 2.49, 0.8, 1, Boltzmann electrons, no collisions | same |
| filter along the field | `nu_v_kpar`, `nu_v = 1`, `p_v = 4` | `hypercollisions`, its defaults |
| hyperviscosity | `d_perp = 0.05`, fourth power | `D_hyper = 0.05`, `p_hyper = 2` |
| ends of the chains | `damp_ends = 0.1` | its default 0.1. Both damp at this over their own step. `ends_step` gives MILCA the step of GX |
| time | RK4, `cfl = 0.9`, to `t = 1000` | `rk3`, `cfl = 0.9`, to `t = 1000` |
| gyroaverage | `J0` at the nodes, in every term | first 4 terms of its Laguerre series, in the bracket at 5 nodes |
| initial state | random, amplitude 1e-3 | random density, amplitude 1e-3 |

```sh
cmake -S . -B build-gpu -G Ninja -DMILCA_ENABLE_CUDA=ON && ninja -C build-gpu gk_tube_turb
sbatch benchmarks/gk2-cbc-gx/cyclone.sbatch $PWD $PWD/build-gpu/gk_tube_turb GX
python3 -I benchmarks/gk2-cbc-gx/heat_flux.py 300 m*.q.dat h*.out.nc > heat_flux.csv
```
