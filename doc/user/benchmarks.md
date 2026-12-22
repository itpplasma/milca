---
title: Benchmarks
---

The figures on the [Grad-Shafranov](grad-shafranov.html) and
[nested 3D](nested-equilibrium.html) pages are computed by every
documentation build. The comparisons below need long runs and the other codes,
so each directory records its inputs, commands and measured numbers.

## Magnetohydrodynamics

Equilibrium, stability, Alfvén waves, nonlinear and reduced MHD:
[MHD benchmarks](mhd/benchmarks.html).

## Transport, turbulence and numerics

| Benchmark | Reference |
|---|---|
| [Monoenergetic 3D coefficients](https://github.com/itpplasma/milca/tree/main/benchmarks/mono3d) | MONKES, rabe |
| [NTV torque and gradient kernel](https://github.com/itpplasma/milca/tree/main/benchmarks/ntv) | cost on a synthetic circular field |
| [Saturated Hasegawa-Wakatani turbulence](https://github.com/itpplasma/milca/tree/main/benchmarks/drift-turbulence) | published particle fluxes of hw2d and other codes |
| [Error-control measurements](https://github.com/itpplasma/milca/tree/main/benchmarks/error-control) | claim strength, error-bar width and cost per solver |
| [CPU precision](https://github.com/itpplasma/milca/tree/main/benchmarks/cpu-precision) and [GPU precision](https://github.com/itpplasma/milca/tree/main/benchmarks/equilibrium-gpu) | FP64 reference |
| [CUDA Grad-Shafranov solve](https://github.com/itpplasma/milca/tree/main/benchmarks/gs-cuda-solve) | CPU factorisation |

The [benchmark atlas](https://github.com/itpplasma/milca/blob/main/docs/benchmarks.md)
lists the analytic references and how each class of reference is interpreted.
