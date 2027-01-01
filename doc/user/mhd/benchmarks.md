---
title: MHD benchmarks
---

Each directory has a README with the case, the input files or the scripts that
write them for every code, the commands and the results. Data files are
downloaded, not stored. Results and outputs of the comparison codes are in the
open repository [milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data)
(data CC BY 4.0, scripts MIT).

## Equilibrium

| Benchmark | Dimension | Compared with |
|---|---|---|
| [exact fixed boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/gs-phase1) | 2D | Solov'ev and Cerfon-Freidberg solutions |
| [exact free boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-exact) | 2D | Solov'ev solution |
| [free boundary with coils](https://github.com/itpplasma/milca/tree/main/benchmarks/freegs) | 2D | FreeGS |
| [nested surfaces](https://github.com/itpplasma/milca/tree/main/benchmarks/nested) | 3D | exact solutions, VMEC++, DESC, GVEC |
| [public device decks](https://github.com/itpplasma/milca/tree/main/benchmarks/devices) | 2D, 3D | VMEC++ |
| [spline-Fourier map](https://github.com/itpplasma/milca/tree/main/benchmarks/spline-fourier) | 2D, 3D | VMEC++, GVEC |
| [map from space to flux coordinates](https://github.com/itpplasma/milca/tree/main/benchmarks/flux-map-standard) and [against VMEC2000](https://github.com/itpplasma/milca/tree/main/benchmarks/flux-map-vs-vmec) | 2D, 3D | VMEC++, VMEC2000 |
| [flux labels on the quasi-axisymmetric (QA) stellarator](https://github.com/itpplasma/milca/tree/main/benchmarks/label-qa) | 3D | QA vacuum field |
| [free boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-sf) | 2D, 3D | VMEC++ |
| [traced vacuum boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-reference) | 3D | field lines of public coils |
| [QA vacuum field](https://github.com/itpplasma/milca/tree/main/benchmarks/nn1_qa) | 3D | Biot-Savart |
| [LHD coils](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-lhd), [W7-X coils](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-w7x) | 3D | Biot-Savart |
| [Taylor state](https://github.com/itpplasma/milca/tree/main/benchmarks/beltrami) | 2D, 3D | SPEC |
| [multi-region relaxed MHD](https://github.com/itpplasma/milca/tree/main/benchmarks/mrxmhd) | 3D | SPECTRE, Biot-Savart |

## Linear MHD

| Benchmark | Dimension | Compared with |
|---|---|---|
| [published cylinder and torus cases](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#reproduced-benchmarks) | 1D, 2D | published values, as tests |
| [stellarator mode families](https://github.com/itpplasma/milca/tree/main/benchmarks/stellarator-stability) | 3D | TERPSICHORE, M3D-C1, JOREK, published CAS3D and CASTOR3D ([results](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md)) |
| [Alfvén continua, gap modes and fast-ion drive](https://github.com/itpplasma/milca/tree/main/benchmarks/alfven) | 2D, 3D | ALFVEX, STELLGAP, published CAS3D |
| [electron cyclotron waves](https://github.com/itpplasma/milca/tree/main/benchmarks/electron-cyclotron-waves) | 2D, 3D | raytrax, TRAVIS, exact relativistic dispersion relation, measurements on five devices |
| [ion cyclotron waves](https://github.com/itpplasma/milca/tree/main/benchmarks/ion-cyclotron) | 2D | AORSA |
| [neutral beams](https://github.com/itpplasma/milca/tree/main/benchmarks/neutral-beams) | 2D, 3D | BEAMS3D, measurements on JT-60U and W7-X |

## Nonlinear and reduced MHD

| Benchmark | Dimension | Compared with |
|---|---|---|
| [heat transport across an island](https://github.com/itpplasma/milca/tree/main/benchmarks/island-heat-jorek) | 3D, tokamak | JOREK model 183 |
| [island with finite pressure](https://github.com/itpplasma/milca/tree/main/benchmarks/island-pressure-jorek) | 3D, tokamak | JOREK model 183 |
| [tearing mode with vacuum and wall](https://github.com/itpplasma/milca/tree/main/benchmarks/jorek-vacuum) | 2D with n = 1 | JOREK model 199, cylinder theory |

## Solver cost

| Benchmark | Subject |
|---|---|
| [exterior solvers](https://github.com/itpplasma/milca/tree/main/benchmarks/exterior-solvers) | vacuum operators against BIEST and NESTOR |
| [Hiptmair-Xu solver](https://github.com/itpplasma/milca/tree/main/benchmarks/nn1_hx) | iterative against direct vacuum solve |
| [preconditioner in an annular strip](https://github.com/itpplasma/milca/tree/main/benchmarks/response-strip) | linear response |
| [spectral elements](https://github.com/itpplasma/milca/tree/main/benchmarks/gll) | matrix-free nested map |
