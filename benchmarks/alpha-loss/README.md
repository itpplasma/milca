# Loss of alpha particles against SIMPLE

Results and their discussion: [docs/wall-loads.md](../../docs/wall-loads.md#checks).

| File | Content |
|---|---|
| `compare.py` | runs SIMPLE, writes the field of the VMEC file on a grid (R, phi, Z), its last closed surface as wall and the births of SIMPLE, and follows them with MILCA |
| `alpha_loss.f90` | orbits of MILCA in this field, target `benchmark_alpha_loss` |
| `slowing.py` | ARIES-CS: loss of alpha particles until they are slowed down, in MILCA (`alpha_orbits`) and SIMPLE, with the profiles of Ku et al. (2008) |
| `loss.csv` | result: share lost by both codes, time and place of the losses |

The equilibrium of ARIES-CS is `wout_aries.nc` of [`equilibria.py`](../neutron-load/equilibria.py), solved by MILCA from the VMEC input N3ARE in this repository with its pressure and net current.

The equilibrium of the comparison with SIMPLE is `wout_ncsx.nc` of the tests of [SIMPLE](https://github.com/itpplasma/SIMPLE) (MIT), SHA-256 `36926d748099bc7abc138d82bdd4b447d2579f08f50189f27d441cf96c1b51e0`. Lengths are multiplied by 5.3 and the field by 10.9. The
grid reproduces the field strength at the births within 6e-5 (rms).

```sh
cmake --build ../../build --target benchmark_alpha_loss
python3 compare.py ../../build path/to/simple.x wout_ncsx.nc work > loss.csv
cmake --build ../../build --target alpha_orbits
python3 slowing.py ../../build wout_aries.nc work 1 16000 path/to/simple.x
```
