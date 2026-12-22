---
title: MHD gaps and bugs
---

State of December 2026. *Bug* means wrong behaviour of existing code, *open*
an unexplained result, *missing* a part that is not built.

## Equilibrium

| Model | Kind | Item |
|---|---|---|
| Grad-Shafranov | bug | kinks at mesh vertices make the axis and X-point jump ([#735](https://github.com/itpplasma/milca/issues/735)) |
| Grad-Shafranov | bug | success status with undefined target values ([#831](https://github.com/itpplasma/milca/issues/831)) |
| import, coil box, free boundary | bug | ignored error statuses ([#832](https://github.com/itpplasma/milca/issues/832)) |
| flux-aligned mesh | bug | read outside an array when no surface is requested ([#833](https://github.com/itpplasma/milca/issues/833)) |
| nested 3D, free boundary | bug | the test that starts far from the solution ends at a different axis ([#839](https://github.com/itpplasma/milca/issues/839)) |
| direct solve for flux labels on a spatial mesh | bug | a test needs 12 Newton steps where 10 are allowed ([#840](https://github.com/itpplasma/milca/issues/840)) |
| vacuum with islands | bug | island tests fail on macOS arm64 ([#466](https://github.com/itpplasma/milca/issues/466)) |
| Grad-Shafranov, response | bug | tests with tolerances at rounding level fail on macOS arm64 ([#544](https://github.com/itpplasma/milca/issues/544)) |
| multi-region relaxed MHD | open | interfaces must change by less than 1e-6 when the Fourier resolution doubles, which fails for W7-X and is not shown for another case ([#571](https://github.com/itpplasma/milca/issues/571)) |
| multi-region relaxed MHD | bug | no convergence on SPECTRE's QA test input, and exit status 0 ([#843](https://github.com/itpplasma/milca/issues/843)) |
| multi-region relaxed MHD | open | the [W7-X vacuum field](https://github.com/itpplasma/milca/tree/main/benchmarks/mrxmhd) differs from Biot-Savart by up to 1.2e-2, the gate is 1e-4 |
| multi-region relaxed MHD | open | the LHD input is not published, because its field parameters derive from experiment data |
| multi-region relaxed MHD | missing | free boundary without SPECTRE's vacuum data ([draft #553](https://github.com/itpplasma/milca/pull/553)) |

## Linear ideal stability

| Model | Kind | Item |
|---|---|---|
| 3D, LHD, n = 2 family | open | TERPSICHORE finds three unstable modes at 3.86 % central beta, MILCA none ([#837](https://github.com/itpplasma/milca/issues/837)) |
| 3D, W7-X variant | open | the published CAS3D mode with 139 harmonics is not reached |
| 3D | missing | application, free boundary, convergence in the Fourier set, global ballooning |
| 2D | bug | the internal-kink test at \(q_0=0.99\) counts two unstable modes instead of one ([#838](https://github.com/itpplasma/milca/issues/838)) |
| 2D | missing | vacuum and wall, comparison with DCON |
| 1D | open | growth-rate maxima of two external-kink scans: 0.01060 against 0.0102 ± 0.0002 and 0.001503 against 0.00147 |
| 1D averaged stellarator | open | beta threshold and width for a locally flattened pressure in Carreras et al. (2001) not reproduced |
| all | missing | resistive modes, resistive wall, islands in stability, certified bounds, derivatives of eigenvalues |

## Alfvén waves and fast ions

| Model | Kind | Item |
|---|---|---|
| full MHD, `ideal_alfven_vmec` | bug | exits with status 0 and exports a zero mode when the eigensolver fails ([#842](https://github.com/itpplasma/milca/issues/842)) |
| full MHD, W7-X | open | continua differ from the reduced model by about 2 % below 50 kHz at vanishing beta |
| full MHD, W7-X | open | no gap mode found at 4 % beta |
| fast-ion drive | open | growth rate below the published codes above 500 keV, factor 1.6 against CAS3D-K at 52 keV |
| kinetic resonance in 3D wells | bug | the second point of a scan in collision frequency, after 1e-6, does not solve ([#841](https://github.com/itpplasma/milca/issues/841)) |
| 3D fast-ion drive, hybrid model | missing | |

## Linear response

| Model | Kind | Item |
|---|---|---|
| resistive layer | bug | asymptotic matching fails its test at finite pressure |
| reconnected layer | open | flux falls with the layer width at finite pressure ([#433](https://github.com/itpplasma/milca/issues/433)) |
| resistive layer resolved in an annular strip | bug | nearly singular operator ([#560](https://github.com/itpplasma/milca/issues/560), [#564](https://github.com/itpplasma/milca/issues/564)) |
| all | missing | stellarators, resistive wall modes, public comparison with GPEC |

## Nonlinear MHD

| Model | Kind | Item |
|---|---|---|
| visco-resistive | missing | application and input file, 3D states, stellarators, preconditioner for large \(\chi_\parallel/\chi_\perp\) |
| visco-resistive | missing | comparison with JOREK, M3D-C1 or NIMROD |
| island against JOREK | open | the remaining difference of 0.3 % at 2 % beta is not split into resolution, flow and closure |
| vacuum response for JOREK | open | no-wall tearing rate 1.4 to 2.2 times cylinder theory at \(q_0=1.06\), 0.23 to 0.85 times at \(q_0=1.71\) |
| vacuum response for JOREK | missing | n = 0, coils, resistive wall, stellarator boundary |
| walls | missing | the [wall model](https://github.com/itpplasma/milca/blob/main/docs/wall-model.md) is a plan |

JOREK at 963d5790a crashes with an ideal wall (`resistive_wall = .f.`) and with
an empty wall (`n_w = 0`). The
[benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/jorek-vacuum)
describes the workaround.
