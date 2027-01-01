# Stellarator tubes against published runs of GX

Results: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#flux-tube-stellarators).

Data: M. Landreman, J. Y. Choi, C. Alves, P. Balaprakash, R. M. Churchill, R. Conlin and G. Roberg-Clark,
[arXiv:2502.11657](https://arxiv.org/abs/2502.11657), [doi:10.5281/zenodo.14867777](https://doi.org/10.5281/zenodo.14867777), CC BY 4.0. Their `data.h5` is not in the repository.

| File | Content |
|---|---|
| `tubes.py` | draws tubes from each of the five classes of equilibria and writes the input of `gk_tube_turb` |
| `tubes.sbatch` | the runs, one after the other on one card |
| `heat_flux.py` | mean heat flux, standard error and free-energy account against the published value |

| Setting | MILCA | published runs of GX |
|---|---|---|
| points in x, y, along the line | 64, 64, 96 | same |
| velocity | 8 Gauss-Hermite nodes, 4 Gauss-Laguerre nodes | 8 Hermite, 4 Laguerre moments: the same polynomials |
| box | `x0 = y0 = 10`, every mode periodic along a line of length 75.4 `a` | same |
| `a/L_T`, `a/L_n` | of each tube | same |
| electrons, collisions | Boltzmann, Dougherty operator with `nu = 0.01` | same |
| time | to `t = 800`, average over `t > 150` | same |
| filter along the field, hyperviscosity | `nu_v = 1`, `p_v = 4`, `d_perp = 0.05` | not stated in the paper: open |

```sh
uv run --no-project --with numpy,h5py python -I benchmarks/gk3-stellarator-gx/tubes.py data.h5 4 tubes
cd tubes && sbatch ../benchmarks/gk3-stellarator-gx/tubes.sbatch GK_TUBE_TURB
python3 -I benchmarks/gk3-stellarator-gx/heat_flux.py tubes/tubes.csv tubes 150
```
