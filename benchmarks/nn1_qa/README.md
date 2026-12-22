# Vacuum field of the precise QA stellarator

MILCA's non-nested vacuum solver computes the field inside the boundary of the
precise quasi-axisymmetric (QA) configuration from tangential coil data on
that boundary. The reference is the Biot-Savart field of the coils. Case,
boundary map and acceptance rule:
[docs/nn1-qa-benchmark.md](../../docs/nn1-qa-benchmark.md).

| File | Content |
|---|---|
| `qa_data.py` | writes `qa_boundary.dat` (Fourier coefficients of the boundary) and `qa_coils.dat` (16 coils as closed polygons with 192 points and their current) from the public simsopt files |
| `qa_check.py` | flux, normal field, coil distance and map Jacobian, without MILCA |

Boundary and coils come from [simsopt](https://github.com/hiddenSymmetries/simsopt)
(MIT). The configuration is that of Landreman and Paul, Phys. Rev. Lett. 128,
035001 (2022).

The tests download the two files and write the tables to `build/nn1_qa`:

```sh
ctest --test-dir build -R 'nonnested_qa|mrx_.*qa'
python3 -I benchmarks/nn1_qa/qa_check.py build/nn1_qa
```

By hand:

```sh
benchmarks/configurations/fetch.py precise-qa
D=benchmarks/configurations/data/precise-qa
python3 benchmarks/nn1_qa/qa_data.py $D/input.LandremanPaul2021_QA $D/biot_savart_opt.json OUTDIR
```
