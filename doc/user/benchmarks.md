---
title: Benchmarks
---

The figures on the [Grad-Shafranov](grad-shafranov.html) and
[nested 3D](nested-equilibrium.html) pages are computed by every
documentation build. The comparisons below need long runs and the other codes,
so each directory records its inputs, commands and measured numbers.

## Equilibrium

| Benchmark | Reference |
|---|---|
| [Phase 1 P2/P3 convergence and cost](https://github.com/itpplasma/milca/tree/main/benchmarks/gs-phase1) | exact Solov'ev and Cerfon-Freidberg solutions |
| [Exact free-boundary benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-exact) | exact axisymmetric Solov'ev free boundary |
| [Nested-equilibrium comparison](https://github.com/itpplasma/milca/tree/main/benchmarks/nested) | exact 3D equilibria, VMEC++, DESC, GVEC |
| [Nested modes on public device decks](https://github.com/itpplasma/milca/tree/main/benchmarks/devices) | VMEC++ on 21 public fixed-boundary decks |
| [Spline-Fourier benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/spline-fourier) | triangle-Fourier mode, VMEC++, GVEC |
| [Fixed-boundary flux map against VMEC](https://github.com/itpplasma/milca/tree/main/benchmarks/flux-map-vs-vmec) | VMEC2000, analytic field |
| [Flux map on standard decks](https://github.com/itpplasma/milca/tree/main/benchmarks/flux-map-standard) | VMEC++ |
| [Label formulation on the Landreman-Paul QA stellarator](https://github.com/itpplasma/milca/tree/main/benchmarks/label-qa) | reference data on the QA vacuum deck |
| [Free boundary of the spline-Fourier map](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-sf) | VMEC++ free boundary, triangle-Fourier mode |
| [Synthetic three-period free boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/fb3d-synthetic) | VMEC++ |
| [Taylor (Beltrami) field](https://github.com/itpplasma/milca/tree/main/benchmarks/beltrami) | SPEC |
| [LHD coil box](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-lhd) and [W7-X coil box](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-w7x) | Biot-Savart field-line tracing of public coils |
| [Island reconstruction with TIAGO](https://github.com/itpplasma/milca/tree/main/benchmarks/tiago-provider) | synthetic polarisation data |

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
