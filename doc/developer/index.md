---
title: Developer guide
---

## Build presets

| Preset | Directory | Purpose |
|---|---|---|
| `cpu` | `build/` | release build with tests, compiled by [ffc](https://github.com/lazy-fortran/ffc) |
| `gfortran` | `build-gfortran/` | the same with gfortran, which checks the results of ffc |
| `debug` | `build-debug/` | run-time checks of gfortran |
| `dev-fast` | `build-dev-fast/` | fast development build without applications and plotting, per-class test presets |
| `formal` | `build-formal/` | also checks the Lean proofs in `proof/` |

`~/.local/lib/ffc` is a link to `build/ffc/bin` of a checkout of ffc, built with
`fo build --release && fo run --release make_command`. `fo build --compiler gfortran`
takes another compiler for `build/`.

Options: `MILCA_ENABLE_OPENMP` (on), `MILCA_ENABLE_CUDA_GS_SOLVE`,
`MILCA_CHECK_LEAN`, `MILCA_FORTSYM_BUILD` (regenerate kernels), see
`CMakeLists.txt` and `CMakePresets.json`.

## Tests

```sh
ctest --test-dir build -R '^spline_fourier_map_derivatives$'
ctest --test-dir build -j 32 -L equilibrium -LE slow
fo test --release
```

Tests carry a tier label (`fast` or `slow`) and model-class labels (`core`,
`fem2d`, `pairs`, `equilibrium`, `mhd`, `classical`, `quantum`, `continuum`,
`apps`). Tests declare the processors they use, and `-j N` runs as many as fit
in N processors. [fo](https://github.com/lazy-fortran/fo) `test`
runs the tests that have not passed with the same program and data before.

After a merge, `.github/ci/check` compiles what changed since the last check and
`.github/ci/affected` runs the tests whose program, files or data changed, which
takes minutes. Merges during a check are checked together by the next one, whose
log lists them. At night the whole suite runs with the slow tests.

## Code layout

| Path | Content |
|---|---|
| `src/core`, `src/field`, `src/fem2d` | species, laboratory slice, field shells, curved triangles and Grad-Shafranov linear algebra |
| `src/equilibrium` | Grad-Shafranov, flux maps, equilibrium state and harness |
| `src/mhd` | 3D maps, free boundary, non-nested and relaxed equilibria, linear and nonlinear MHD |
| `src/continuum`, `src/pairs`, `src/classical`, `src/quantum` | kinetic, collision, microscopic and quantum models |
| `src/import`, `src/adapters` | readers of GVEC, DESC, SPECTRE, VMEC and EQDSK files |
| `src/apps` | result files, device and mgrid readers shared by applications |
| `src/generated` | FortSym output, committed so that builds need no FortSym |
| `gen/` | FortSym generators of `src/generated` and symbolic checks |
| `app/` | applications and demos |
| `test/` | tests, registered in `CMakeLists.txt` and labelled in `cmake/milca_test_labels.cmake` |
| `examples/` | input decks and the documentation programs in `examples/doc` |
| `theory/derivations/` | derivations referenced by code and tests |
| `proof/` | Lean proofs of continuous reference results |
| `docs/` | design specifications, one per model or method |
| `doc/` | pages of this site |

## Rules

[AGENTS.md](https://github.com/itpplasma/milca/blob/main/AGENTS.md) holds the
rules for every contribution: clean-room source provenance, verification
first, one mathematical definition per operator, generated pointwise
kernels with derivatives, and the library boundaries.
[DESIGN.md](https://github.com/itpplasma/milca/blob/main/DESIGN.md) holds the
architecture and
[ROADMAP.md](https://github.com/itpplasma/milca/blob/main/ROADMAP.md) the
priorities. The specification of a model in
[`docs/`](https://github.com/itpplasma/milca/blob/main/docs/README.md) lists
its equations, sources and checks, and a change to the model updates it.

## Libraries

| Library | Role |
|---|---|
| [FortSym](https://github.com/lazy-fortran/fortsym) | symbolic kernels and their derivatives |
| [FortNum](https://github.com/lazy-fortran/fortnum) | numerics, interval arithmetic, BLAS and LAPACK |
| [FortFEM](https://github.com/lazy-fortran/fortfem) | meshes, finite and boundary elements |
| [FortSparse](https://github.com/lazy-fortran/fortsparse) | sparse matrices and factorisations |
| [FortIO](https://github.com/lazy-fortran/fortio) | NetCDF-4 results |
| [FortPlot](https://github.com/lazy-fortran/fortplot) | figures |
| [libneo](https://github.com/itpplasma/libneo) | coil and Boozer file readers |

A defect in one of them is fixed there and the pin in `CMakeLists.txt`
raised.

## This site

```sh
fo doc
```

`fo doc` builds and runs the programs listed as `fo_doc_examples` in
`ford.md`, which write their figures and output to `build/doc-media/`, then
runs [fdoc](https://github.com/lazy-fortran/fdoc) on `ford.md` into
`build/doc/`. Pages are in `doc/`, API documentation comes from `!>` and `!!`
comments in `src/`.
