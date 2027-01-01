# MILCA

<a href="https://raw.githubusercontent.com/itpplasma/milca/pr-assets/branding/milca.png"><img src="https://raw.githubusercontent.com/itpplasma/milca/pr-assets/branding/milca_small.png" alt="MILCA" width="420"></a>

**Documentation: <https://itpplasma.github.io/milca/>**

MILCA (Multiphysics Integrated Laboratory for Certified Approximations) is a
Fortran laboratory for plasma models, from MHD equilibria to kinetic
transport, with generated derivatives and error bounds.

<a href="https://fortran-lang.org/"><img src="https://raw.githubusercontent.com/fortran-lang/assets/cc6fafc67918ea2daef46b965dcec67ed19ef585/powered_by_fortran/wide/powered_by_Fortran_wide.svg" alt="Powered by Fortran" width="240"></a>

## Install

[ffc](https://github.com/lazy-fortran/ffc) in `~/.local/lib/ffc`, CMake 3.22 or newer and Ninja:

```sh
cmake --preset cpu
cmake --build --preset cpu
```

With GNU Fortran 13 or newer instead of ffc, the first line is
`cmake --preset cpu -DCMAKE_Fortran_COMPILER=gfortran`.

Requirements and options:
[getting started](https://itpplasma.github.io/milca/page/user/getting-started.html).

## Example

```sh
./build/doc_solovev
```

solves a fixed-boundary Grad-Shafranov equilibrium on P1, P2 and P3 elements
and prints its error against the exact Solov'ev solution. Code, output and
figures:
[Grad-Shafranov equilibrium](https://itpplasma.github.io/milca/page/user/grad-shafranov.html).

## Documentation

- [User guide](https://itpplasma.github.io/milca/page/user/index.html)
- [Magnetohydrodynamics](https://itpplasma.github.io/milca/page/user/mhd/index.html):
  equilibrium, stability, Alfvén waves, nonlinear MHD, benchmarks, open problems
- [Developer guide](https://itpplasma.github.io/milca/page/developer/index.html)
- [API reference](https://itpplasma.github.io/milca/lists/modules.html)

MIT license, see [LICENSE](LICENSE).
