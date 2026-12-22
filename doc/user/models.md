---
title: Equilibrium models
---

\(B\) magnetic field, \(J=\nabla\times B/\mu_0\) current density, \(p\)
pressure, \(\psi\) poloidal flux per radian, \(F=RB_\varphi\), \(q\) safety
factor, \(\iota\) rotational transform, \(s\) normalised toroidal flux,
\(W\) the ideal-MHD energy below. \(X\) maps flux coordinates to space, \(u\)
is its inverse. NN1 and NN2 are the first two stages of the non-nested
solver, vacuum and with pressure transport.

Programs, input files and comparisons: [MHD equilibrium](mhd/equilibrium.html).

| Model | Equations | Program or module | Specification |
|---|---|---|---|
| Grad-Shafranov, fixed boundary | \(\Delta^*\psi=-\mu_0R^2p'-FF'\) | `grad_shafranov_demo`, `milca_grad_shafranov` | [grad-shafranov](https://github.com/itpplasma/milca/blob/main/docs/grad-shafranov.md) |
| Grad-Shafranov, prescribed q | same, \(FF'\) from \(q(\psi)\) and the toroidal flux | `grad_shafranov_demo`, `milca_gs_inverse` | [gs-inverse](https://github.com/itpplasma/milca/blob/main/docs/gs-inverse.md) |
| Grad-Shafranov, free boundary | same, coupled to the coil field by boundary elements | `gs_free`, `milca_gs_free_boundary` | [gs-free-boundary](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md) |
| Nested 3D, triangle-Fourier | \(\min W[X]\), \(X\): flux coordinates to space, triangles times Fourier | `nested_equilibrium`, `milca_ideal_map` | [ideal-map-3d](https://github.com/itpplasma/milca/blob/main/docs/ideal-map-3d.md) |
| Nested 3D, spline-Fourier | \(\min W[X]\), B-splines in \(\sqrt s\) times Fourier | `nested_equilibrium`, `milca_spline_fourier_map` | [spline-fourier-map](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md) |
| Nested 3D, direct flux map | \(\min W[u]\), \(u\): space to flux coordinates | `nested_equilibrium` with `direction = 'direct'`, `milca_spline_fourier_flux_map`, `milca_flux_map_3d` | [flux-map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md) |
| Nested 3D, free boundary | \(\min W\) plus the vacuum energy in the coil field | `nested_equilibrium` with `free_boundary`, `gs_free_3d` | [ideal-free-boundary](https://github.com/itpplasma/milca/blob/main/docs/ideal-free-boundary.md), [free-boundary-theory](https://github.com/itpplasma/milca/blob/main/docs/free-boundary-theory.md) |
| NN1, non-nested vacuum | \(\nabla\times B=0\), \(\nabla\cdot B=0\), given \(B\cdot n\) | `coil_box_vacuum`, `milca_equilibrium_nonnested` | [equilibrium-nonnested](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested.md) |
| NN2, resistive relaxed | \(J\times B=\nabla p\) with anisotropic heat transport and loop voltage | `coil_box_equilibrium`, `milca_nonnested_coupled` | [equilibrium-nonnested-nn2](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested-nn2.md) |
| Taylor (Beltrami) | \(\nabla\times B=\mu B\) | `milca_nonnested_beltrami` | [equilibrium-beltrami](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-beltrami.md) |
| MRxMHD, multi-region relaxed MHD | Beltrami regions separated by ideal interfaces in pressure balance | `milca_mrx_beltrami` (relaxed region) | [equilibrium-mrxmhd](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-mrxmhd.md) |
| Islands | non-nested fields with islands and stochastic regions | `milca_nonnested_*` | [island-equilibrium](https://github.com/itpplasma/milca/blob/main/docs/island-equilibrium.md) |

The ideal-MHD energy of the nested models is

$$
W=\int\Big(\frac{|B|^2}{2\mu_0}-p\Big)\,dV
$$

at fixed toroidal and poloidal fluxes, which the frozen \(\iota\) or current
profile prescribes. Exact references (Solov'ev,
Landreman's analytic 3D families) are in the
[benchmark atlas](https://github.com/itpplasma/milca/blob/main/docs/benchmarks.md).

Imported VMEC, GVEC, DESC and SPECTRE states are starting points.
`milca_import` converts their inputs, and MILCA re-solves them in its own
model ([equilibrium-import](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-import.md)).
