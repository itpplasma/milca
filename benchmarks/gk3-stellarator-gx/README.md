# Stellarator tubes against published runs of GX

Results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#flux-tube-stellarators).

Data: M. Landreman, J. Y. Choi, C. Alves, P. Balaprakash, R. M. Churchill, R. Conlin and G. Roberg-Clark,
[arXiv:2502.11657](https://arxiv.org/abs/2502.11657), [doi:10.5281/zenodo.14867777](https://doi.org/10.5281/zenodo.14867777), CC BY 4.0. Their data set (`data.h5` below, a file of the Zenodo record) is not in the repository.

| File | Content |
|---|---|
| `tubes.py` | draws tubes from each of the five classes of equilibria and writes the input of `gk_tube_turb` |
| `tubes.sbatch` | the runs, one after the other on one card |
| `heat_flux.py` | mean heat flux, standard error and free-energy account against the published value |
| `eik.py` | a tube as geometry file and input of GX |
| `same_state.sh` | both codes from one initial state of finite amplitude, mode by mode |
| `seeds.sh` | the small tube, 32 x 32 x 96 points and equal velocities, many random initial states in both codes |

| Setting | MILCA | published runs of GX |
|---|---|---|
| points in x, y, along the line | 64, 64, 96 | same |
| parallel velocity | 8 Gauss-Hermite nodes | 8 Hermite moments: the same polynomials |
| perpendicular velocity | 4 Gauss-Laguerre nodes in `mu B_min`, `J0` at the nodes | 4 Laguerre moments in `mu B(z)`, `J0` by its Laguerre series: other functions, whose effect on the heat flux is [measured](../../docs/gyrokinetics.md#nonlinear-flux-tube-card) in the Cyclone case |
| `v_par^2` of the curvature drift | square at the nodes, with `v2_hermite` the matrix of GX | matrix among the Hermite moments, [measured](../../docs/gyrokinetics.md#flux-tube-square) |
| box | `x0 = y0 = 10`, every mode periodic along a line of length 75.4 `a` | same |
| `a/L_T`, `a/L_n` | of each tube | same |
| electrons, collisions | Boltzmann, Dougherty operator with `nu = 0.01` | same |
| time | to `t = 800`, average over `t > 150` | same |
| filter along the field | `nu_v_kpar`, `nu_v = 1`, `p_v = 4` | `hypercollisions` with its defaults: the same formula and numbers |
| hyperviscosity | `d_perp = 0.05`, fourth power | `D_hyper = 0.05`, default `p_hyper = 2`: same |
| time step | RK4, `cfl = 0.9` | `rk3`, `cfl = 0.9`, at most 0.1 |

The settings of GX are those of `gx.in` of the runs with varied gradients, in the archive `20250119-01-gyrokinetics_machine_learning_zenodo.20250213.tar` of the same record.
The file is the same for the ellipses, the QUASR configurations and the random boundaries with 4 and 5 field periods. Those with 2 and 3 periods were not looked up. Defaults are those of GX 3865a53.

**Erratum of the data set.** `Q_stds` in `data.h5` is a copy of `Q_avgs`, in all 100705 tubes and for fixed and varied gradients. The script `20250102-01-020_create_hdf5_dataset.py` of the archive writes
`Q_avgs_without_FSA_grad_x` under both names, and likewise for `Q_stds_divided_by_FSA_grad_x`. The true values are in `20250102-01-GX_results_for_random_gradients_allConfigs_filtered.pkl` of the archive, in the
same order, as `Q_stds_without_FSA_grad_x`. Where the heat flux exceeds 1 the standard deviation in time is 18 % of the mean in the median tube and above 53 % in one of twenty.

```sh
uv run --no-project --with numpy,h5py python -I benchmarks/gk3-stellarator-gx/tubes.py data.h5 4 tubes
cd tubes && sbatch ../benchmarks/gk3-stellarator-gx/tubes.sbatch GK_TUBE_TURB
python3 -I benchmarks/gk3-stellarator-gx/heat_flux.py tubes/tubes.csv tubes 150
```
