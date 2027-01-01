# Rating and design of stellarators and tokamaks: roadmap

Which fusion gain \(Q\) does a device reach, does it stay stable, do its walls survive, and how much of this is left with real coils?
This page orders the work on that question. The models and their gates are in the [prediction roadmap](prediction-roadmap.md),
the [MHD roadmap](mhd-roadmap.md) and [gyrokinetics](gyrokinetics.md), their evidence in [model confidence](model-confidence.md).

## Three levels

| Level | Use | Requirement |
|---|---|---|
| 1 fast | every step of an optimisation, samples of errors, reconstruction | exact derivatives in shape, coils and profiles |
| 2 reference | the few remaining candidates | resolves the mechanism that level 1 replaces |
| 3 measurement | published discharges and open data | not used to choose a coefficient |

Level 2 and 3 correct level 1. A fast model or proxy stays in the objective only if it passes this test on configurations that were not
used to fit it: of 100 configurations, at least 9 of the 10 best by level 2 are among the 30 best by level 1. Otherwise it is
replaced, or its range enters instead of its value.

## Criteria

"Coils" means a derivative down to points and currents of the coils.

| Criterion | Level 1 | Derivative | Level 2 | Evidence and weakness |
|---|---|---|---|---|
| equilibrium, free boundary | nested surfaces | done, coils | islands and stochastic regions | W7-X vacuum surfaces below 1e-5, plasma part medium |
| islands, error field | resonant field, island width | done, coils, without plasma response | equilibrium with islands | LHD islands grow and shrink more than MHD describes |
| ideal and resistive stability | growth rate, ballooning | done, coils | nonlinear MHD | W7-AS and LHD show no hard limit, so a growth rate is a cost and not a veto |
| neoclassical transport, \(E_r\) | effective ripple, drift kinetics on a surface | missing in 3D | NEO-2, SFINCS, global orbits | W7-X indirectly |
| bootstrap current | drift kinetics on a surface | missing in 3D | the same | W7-X within its uncertainties |
| turbulence: ions, electrons, trapped electrons, electromagnetic | linear modes on a field line, 0.04 to 0.1 s per mode | done, line and plasma | nonlinear flux tube, then global | tokamaks within a factor of 1.3 to 1.5, stellarators [1.9](gyrokinetics.md#stellarator-flux-rule) |
| impurities in the core | neoclassical and turbulent flux | profiles only | drift kinetics with potential on the surface | W7-X and W7-AS confinement times, comparison open |
| alpha particles | ripple and drift proxies | missing | orbits to the wall, with Alfvén modes | no stellarator heated by alpha particles exists, codes differ by 0.2 to 1 % of the alphas |
| heat load, detachment | line model, 0.06 ms | done in its inputs | 3D fluid with atoms, drifts and impurities, then kinetic ions and electrons | TCV-X21 within 1.4 and 2.0 errors, W7-X load of the right size |
| edge turbulence, width of the heat flux | diffusivities with a fitted law | done in the coefficients | open fluid turbulence codes, later global gyrokinetics | TCV-X21 poor at the divertor |
| \(Q\), operating point | [operating map](operating-map.md), 2 µs per state | done in its inputs | profiles with all fluxes above | JET fusion power, confinement of stellarators outside of the fit within a factor of 1.6 |
| engineering | coil distance and curvature, neutron load | in part | wall loads in 3D | |
| tokamak only: edge barrier, vertical stability, disruption, runaway electrons, 3D torque | done | in part | nonlinear MHD, kinetics | edge barrier within a factor of 1.4 |

## Robust design

With the derivative \(g\) of a criterion \(f\) in the coil points, its second derivative \(H\) and the covariance \(C\) of the coil errors

$$\langle f\rangle\approx f_0+\tfrac12{\rm tr}(HC),\qquad \sigma_f^2\approx g^{\rm T}Cg. \tag{1}$$

One adjoint gives \(g\), so a robust objective costs about as much as a plain one. (1) fails where a small error opens an island, moves a
rational surface or crosses a threshold. Candidates near such an event are sampled with solved states. Uncertain profiles, density,
impurity content and wall conditions enter \(C\) like coil errors. A candidate is rated by the distribution of \(Q\) and by the
probability that every limit holds.

## Order of work

### A. Small work, large gain

| | Work | Reason | Done when |
|---|---|---|---|
| A1 | bremsstrahlung and heat of the ions from alpha particles (X7) | enters every \(Q\) | done: within 0.2 % and 2 % of integrals over cross sections and friction |
| A2 | heat flux of the nonlinear Cyclone case on the CPU | basis of every nonlinear run | done: \(7.6\pm0.2\) against \(7.2\pm0.8\) of GX |
| A3 | fit of the edge coefficients to TCV-X21 in one field direction | separates coefficients from missing processes | done: the other direction is predicted to 1.9 measurement errors, next are the potential and \(T_e\) at the plates ([plasma-edge](https://github.com/itpplasma/plasma-edge/blob/main/PLAN.md)) |
| A4 | derivatives of growth rates and quasilinear fluxes, equation (2) | turbulence enters the objective | done: differences within 2e-6, at half the cost of a mode. Open: turning points between grid points |
| A5 | derivatives of 3D neoclassical coefficients, \(E_r\) and bootstrap current, then effective ripple | adjoint of an existing linear solve | differences within 1e-6, MONKES and SFINCS cases |
| A6 | flux rule for stellarators (X6) | largest error in \(Q\) of a stellarator | [factor of 1.9](gyrokinetics.md#stellarator-flux-rule) on configurations left out, before 3.0. Not reached: 1.5, which a regression on the linear modes of the same runs gives |
| A7 | alpha losses, particle by particle (X1) | decides between proxies | the same births give the same losses |

With the field equation \(M(\omega,p)\phi=0\) and the left vector \(\psi^\dagger M=0\)

$$\frac{d\omega}{dp}=-\frac{\psi^\dagger(\partial M/\partial p)\phi}{\psi^\dagger(\partial M/\partial\omega)\phi}. \tag{2}$$

### B. One objective from coils to \(Q\)

| | Work | Done when |
|---|---|---|
| B1 | profiles and equilibrium solved together with the fluxes of A4 to A6, impurities, alpha heating and edge value | \(dQ/d(\text{coils})\) agrees with solved states |
| B2 | proxies against level 2 on a set of public configurations | table of proxies that pass and fail |
| B3 | spread of all criteria from coil errors by (1), samples near events | spread agrees with solved samples |
| B4 | edge solver on the GPU: single precision factors, residual in double precision | same solution and derivatives as on the CPU, total time measured |
| B5 | W7-X edge with drifts, atoms and impurities | published loads, detachment, up-down asymmetry |
| B6 | nonlinear flux tube on the GPU with kinetic electrons and \(\delta B\), [design and first kernels](gyrokinetics.md#nonlinear-flux-tube-gpu) | flux of GX and GKX within the error, in less time than GX |
| B7 | every level 1 model as provider of [TIAGO](https://github.com/itpplasma/tiago) with JVP and VJP | synthetic discharge recovered, then an open one, posterior handed to B3 |

### C. Mechanisms in depth

| | Work | Corrects |
|---|---|---|
| C1 | kinetic ions and electrons in the poloidal plane and in 3D, potential included | \(T_i\), \(E_r\), loads of B5 |
| C2 | molecules, pumping, tungsten and helium at the wall | detachment, dilution |
| C3 | global gyrokinetics, Vlasov and particles (P1j, P1k) | A6 near islands, edge and at low shear |
| C4 | Alfvén modes with fast ions | alpha losses |
| C5 | nonlinear MHD above the linear limit | cost of a growth rate |
| C6 | edge turbulence on TCV-X21 with open GPU codes, FELTOR and DRBX first | law for the width of the heat flux |

A, B4 and B6 can run side by side. C starts where a level 2 result decides between candidates.

## Reconstruction

TIAGO holds the sensors and the posterior, MILCA the states. The same derivatives serve design and reconstruction. A3 is the first
case for the edge. Missing for a complete discharge are bolometers, spectroscopy of the divertor and infrared loads of the
thermal plasma.

## Speed

| Topic | Rule |
|---|---|
| order of gains | algorithm, then number of operations, then precision, then the GPU |
| GPU code | CUDA from FortSym through FortGen. The NVIDIA output of [fortback](https://github.com/lazy-fortran/fortback/blob/main/docs/nv.md) replaces it when it has double precision and runs the midpoint step of SIMPLE in at most 1.25 times the time of CUDA |
| precision | single precision with double precision sums and residuals, as all available cards are slow in double precision |
| machines | tests on one RTX 5060 Ti, production on the RTX PRO 6000 of sCluster, small scans on the T4 of aCluster |
| needed in FortGen | loops with neighbour access and reductions ([#3](https://github.com/lazy-fortran/fortgen/issues/3)), launch code ([#57](https://github.com/lazy-fortran/fortgen/issues/57)) |
| needed in FortNum, FortSparse | batched FFT ([#192](https://github.com/lazy-fortran/fortnum/issues/192)), LU on the card ([#79](https://github.com/lazy-fortran/fortsparse/issues/79)), until then cuDSS as an option |
