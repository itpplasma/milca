---
title: Getting started
---

## Requirements

| Tool | Version |
|---|---|
| [ffc](https://github.com/lazy-fortran/ffc), installed as in the [Developer guide](../developer/index.html) | newest |
| or GNU Fortran with `real128` | 13 or newer |
| C compiler | any |
| CMake | 3.22 or newer |
| Ninja | any |
| `ncdump` (netCDF) | optional, to read result files |

BLAS and LAPACK come from FortNum. The first configure fetches the pinned
Fortran dependencies (FortNum, FortFEM, FortSparse, FortIO, FortPlot, libneo)
and needs network access.

## Build

```sh
cmake --preset cpu
cmake --build --preset cpu
```

The preset takes ffc. With GNU Fortran the first line is
`cmake --preset cpu -DCMAKE_Fortran_COMPILER=gfortran`.

Programs land in `build/`. The `debug` preset adds run-time checks, the
`formal` preset also checks the Lean theorems (see
[Developer guide](../developer/index.html)).

## First run

```sh
./build/doc_solovev
```

```text
{!build/doc-media/doc_solovev.txt!}
```

The program solves the fixed-boundary Grad-Shafranov equation and writes two
SVG figures to the working directory. Its source and figures are on the
[Grad-Shafranov page](grad-shafranov.html).

## Applications

Applications read a Fortran namelist from `--config FILE`, write a NetCDF-4
result with the literal and resolved configuration and provenance under
`output/`, and stop with exit status 1 on a failed solve.

```sh
./build/grad_shafranov_demo --config examples/grad_shafranov_circle.in
./build/nested_equilibrium --config examples/nested-equilibrium/circular-tokamak.nml
ncdump -v iotaf_axis,wb output/nested_equilibrium.nc
```

| Program | Model | Input |
|---|---|---|
| `grad_shafranov_demo` | fixed-boundary Grad-Shafranov, forward or prescribed q | namelist `grad_shafranov` |
| `gs_free` | free-boundary Grad-Shafranov with coils | namelist `gs_free` |
| `nested_equilibrium` | nested 3D equilibrium, fixed or free boundary | namelist `nested_input`, see [nested 3D equilibrium](nested-equilibrium.html) |
| `mhd_stability` | kink, tearing and ballooning modes of a VMEC equilibrium | namelist `stability` as only argument, see [linear stability](mhd/stability.html) |
| `milca_import` | converts GVEC, DESC, SPECTRE and VMEC inputs to `nested_input` | input of the other code or a VMEC `wout` file |
| `milca_demo` | 1X1V free streaming with a continuous error band | `--snapshot` |

Example inputs are in
[`examples/`](https://github.com/itpplasma/milca/tree/main/examples).

## Tests

```sh
ctest --preset cpu -R '^doc_solovev$'
ctest --test-dir build -j 8 -L equilibrium -LE slow
```

Select tests by name (`-R`) or label (`-L`, `-LE` excludes), see the
[developer guide](../developer/index.html). The full suite runs for hours.
