# Loss of alpha particles against SIMPLE

Results and their discussion: [docs/wall-loads.md](../../docs/wall-loads.md#checks).

| File | Content |
|---|---|
| `compare.py` | runs SIMPLE, writes the field of the VMEC file on a grid (R, phi, Z), its last closed surface as wall and the births of SIMPLE, and follows them with MILCA |
| `alpha_loss.f90` | orbits of MILCA in this field, target `benchmark_alpha_loss` |
| `slowing.py` | ARIES-CS: loss of alpha particles until they are slowed down, in MILCA (`alpha_orbits`) and SIMPLE, with the profiles of Ku et al. (2008) |
| `long.py`, `long.csv` | births lost within 0.1 and 1 s in MILCA, SIMPLE, FIRM3D, ESSOS and ASCOT5 in 16 equilibria |
| `gpu.py`, `gpu.csv` | one run of MILCA, SIMPLE or FIRM3D with the same births on a card or on the CPU, and the results: time, energy error, losses ([discussion](../../docs/markers.md#time-and-losses)) |
| `loss.csv` | result: share lost by both codes, time and place of the losses |

The equilibrium of ARIES-CS is `wout_aries.nc` of [`equilibria.py`](../neutron-load/equilibria.py), solved by MILCA from the VMEC input N3ARE in this repository with its pressure and net current.

The equilibrium of the comparison with SIMPLE is `wout_ncsx.nc` of the tests of [SIMPLE](https://github.com/itpplasma/SIMPLE) (MIT), SHA-256 `36926d748099bc7abc138d82bdd4b447d2579f08f50189f27d441cf96c1b51e0`. Lengths are multiplied by 5.3 and the field by 10.9. The
grid reproduces the field strength at the births within 6e-5 (rms).

The comparison up to 1 s takes equilibria, births and loss times of the other codes from [simple-benchmark](https://github.com/itpplasma/simple-benchmark) (not public yet) at 74bf95a, with SIMPLE v2.2.0, FIRM3D 607f2588,
ESSOS 8c921410 and ASCOT5 5d7ecde1. Its `jobs/milca.sbatch` runs MILCA ([#1193](https://github.com/itpplasma/MILCA/pull/1193)). The equilibria are public, with sources and checksums in its `results/equilibria.tsv`. Births are near half of the flux (0.46 to 0.50), 3.5 MeV, without collisions. Codes with 1024 births follow the first 1024. `z` is the difference over the root of the number of births that only one of both loses.
Rows with `milca` as code compare MILCA at the tolerance 1e-9 (`1s-fine-*.json`, variants `K, tolerance 1e-9` and `no K, tolerance 1e-9` of `milca_run.py`) with MILCA at 1e-8.

`gpu.py` takes births and equilibria from the same place, SIMPLE v2.2.0 built with `SIMPLE_ENABLE_CUDA=ON`, and MILCA with `MILCA_ENABLE_CUDA=ON`. The runs of `gpu.csv` had the card or the node for themselves, except those
of 1 ms with three tolerances, whose card had a second job, so that their times are up to twice too long. It can run FIRM3D ae063c1d (MIT), whose times are not in the table yet.

```sh
OMP_NUM_THREADS=8 python3 gpu.py milca ../../build/alpha_orbits gpu wout_LP-QA.nc births_LP-QA.npz 1e-2 2048 1e-8 runs.jsonl
OMP_NUM_THREADS=8 python3 gpu.py simple path/to/simple.x gpu wout_LP-QA.nc births_LP-QA.npz 1e-2 2048 midpoint runs.jsonl
```

```sh
python3 long.py path/to/simple-benchmark path/to/runs/milca > long.csv
```

```sh
cmake --build ../../build --target benchmark_alpha_loss
python3 compare.py ../../build path/to/simple.x wout_ncsx.nc work > loss.csv
cmake --build ../../build --target alpha_orbits
python3 slowing.py ../../build wout_aries.nc work 1 16000 path/to/simple.x
```
