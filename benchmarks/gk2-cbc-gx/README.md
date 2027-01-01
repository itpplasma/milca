# Nonlinear Cyclone case against GX

Results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#nonlinear-flux-tube-card).

| File | Content |
|---|---|
| `cyclone.nml`, `cyclone_gx.in` | the case for `gk_tube_turb` and for GX, the latter from `benchmarks/nonlinear/cyclone` of [GX](https://bitbucket.org/gyrokinetics/gx) 3865a53 (MIT) with the geometry file `test/data/gk-cbc/cbc24.eik.out` |
| `cyclone.sbatch` | three random initial states with both codes on one card |
| `heat_flux.py`, `heat_flux.csv` | mean heat flux, its standard error and the free-energy account of each run |
| `small.in`, `det_*.in`, `res_*.in`, `gx_init.py`, `gx_small.sbatch`, `compare.py` | small case from one initial state, mode by mode |

Settings of both codes:

| Setting | MILCA | GX |
|---|---|---|
| points in x, y, along the line | 192, 64, 24 | same |
| velocity | 8 Gauss-Hermite nodes, 4 Gauss-Laguerre nodes | 8 Hermite, 4 Laguerre moments: the same polynomials |
| box | `y0 = 28.2`, linked by twist and shift | same |
| `a/L_T`, `a/L_n`, `T_i/T_e` | 2.49, 0.8, 1, Boltzmann electrons, no collisions | same |
| filter along the field | `nu_v_kpar`, `nu_v = 1`, `p_v = 4` | `hypercollisions`, its defaults |
| hyperviscosity | `d_perp = 0.05`, fourth power | `D_hyper = 0.05`, `p_hyper = 2` |
| ends of the chains | `damp_ends = 0.1` | its default 0.1 |
| time | RK4, `cfl = 0.9`, to `t = 1000` | `rk3`, `cfl = 0.9`, to `t = 1000` |
| gyroaverage of the bracket | product of `J0` at the nodes | Laguerre transform with its own number of nodes |
| initial state | random, amplitude 1e-3 | random density, amplitude 1e-3 |

```sh
cmake -S . -B build-gpu -G Ninja -DMILCA_ENABLE_CUDA=ON && ninja -C build-gpu gk_tube_turb
sbatch benchmarks/gk2-cbc-gx/cyclone.sbatch $PWD $PWD/build-gpu/gk_tube_turb GX
python3 -I benchmarks/gk2-cbc-gx/heat_flux.py 300 cbc_*.q.dat h*.out.nc > heat_flux.csv
```
