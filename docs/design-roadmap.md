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
| neoclassical transport, \(E_r\) | effective ripple, drift kinetics on a surface | done in the harmonics of the field, the effective ripple to 10 % | NEO-2, SFINCS, global orbits | W7-X indirectly |
| bootstrap current | drift kinetics on a surface | done in the harmonics of the field | the same | W7-X within its uncertainties |
| turbulence: ions, electrons, trapped electrons, electromagnetic | linear modes on a field line, 0.04 to 0.1 s per mode | done, line and plasma | nonlinear flux tube, then global | tokamaks within a factor of 1.3 to 1.5, stellarators [1.9](gyrokinetics.md#stellarator-flux-rule) |
| impurities in the core | neoclassical and turbulent flux | profiles only | drift kinetics with potential on the surface | W7-X and W7-AS confinement times, comparison open |
| alpha particles | ripple and drift proxies | missing | orbits to the wall, with Alfvén modes | no stellarator heated by alpha particles exists, codes differ by 0.2 to 1 % of the alphas |
| heat load, detachment | line model, 0.06 ms | done in its inputs | 3D fluid with atoms, drifts and impurities, then kinetic ions and electrons | TCV-X21 within 1.4 and 2.0 errors, W7-X load of the right size |
| edge turbulence, width of the heat flux | diffusivities with a fitted law | done in the coefficients | open fluid turbulence codes, later global gyrokinetics | TCV-X21 poor at the divertor |
| \(Q\), operating point | [operating map](operating-map.md), 2 µs per state | done in its inputs | profiles with all fluxes above | JET fusion power, confinement of stellarators outside of the fit within a factor of 1.6 |
| engineering | coil distance and curvature, neutron load | in part | wall loads in 3D | |
| heating: beams, waves, fast ions | rays of one pass, slowing down on a surface (D3, D5, D6) | done in the inputs of beams and rays | orbits to the wall, full waves | beams and rays against published cases, fast-ion losses open |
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
| A1 | bremsstrahlung and heat of the ions from alpha particles | enters every \(Q\) | done: within 0.2 % and 2 % of integrals over cross sections and friction |
| A2 | heat flux of the nonlinear Cyclone case on the CPU | basis of every nonlinear run | done: \(7.6\pm0.2\) against \(7.2\pm0.8\) of GX |
| A3 | fit of the edge coefficients to TCV-X21 in one field direction | separates coefficients from missing processes | done: the other direction is predicted to 1.9 measurement errors, next are the potential and \(T_e\) at the plates ([plasma-edge](https://github.com/itpplasma/plasma-edge/blob/main/PLAN.md)) |
| A4 | derivatives of growth rates and quasilinear fluxes, equation (2) | turbulence enters the objective | done: differences within 2e-6, at half the cost of a mode. Open: turning points between grid points |
| A5 | derivatives of 3D neoclassical coefficients, \(E_r\) and bootstrap current, then effective ripple | adjoint of an existing linear solve | done: differences within 3e-7, values of SFINCS within 1 %, but the ion particle flux of QA 1.8 % ([drift kinetics](drift-kinetics.md#derivatives-on-a-surface)), derivatives of the effective ripple within about 10 % of the field-line integral |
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

### D. Complete discharges

From launched power and fuel to fusion power, losses and loads, for thin startup plasmas, beam-heated and burning plasmas of any tokamak or stellarator.

| | Work | Missing today | Done when |
|---|---|---|---|
| D1 | one ledger of energy, power, particles and reactions | [one account](power-ledger.md) of `operating_map`, `profile_transport` and `neutral_beam`. Programs of alpha particles, neutrons, p-¹¹B and the edge keep their own definitions | each program writes the same ledger, it closes to rounding, and a comparison of unlike definitions stops with an error |
| D2 | any mixture of H, D, T, He-3 and helium ash, all D-T, D-D and D-He3 channels, beam-target fusion | operating map and profiles take [any mixture](fuel-mixture.md) with all four reactions. Beam ions [react with the plasma](beam-fusion.md) in both, without loss or diffusion of the fast ions. Power and thermal share of JET 42976 [agree within the errors](beam-fusion.md#comparison-with-discharges), the neutrons of TFTR 66887 are 1.1 standard errors low. The average over the slowing ions agrees with DRESS within 0.1 %. Open: orbits and charge exchange in the beam-target reactions of both programs | thermal and beam-target neutrons of published JET and TFTR discharges within their errors |
| D3 | fast ions as orbits from their birth in the beam to the wall (X1, X2), with charge exchange and pulses | [orbits](fast-ions.md#orbits) with charge exchange, pulses and reactions, in tokamaks [to the wall](fast-ions.md#to-the-wall). Open: wall of a stellarator, other codes | deposition, current, pressure and every loss agree with open orbit codes for the same births |
| D4 | shine-through and lost fast ions on wall and ports in 3D, also without plasma | [beam on the triangles of a wall](beam-loads.md) with peak load, its error and the time until the surface is too hot, as BBNBI. Lost ions, their atoms and the ions of the gas in the duct on the same wall. Open: loads published with the shape of the tiles, gas along a real duct, another code for the ions born outside | peak load converged in triangles and markers, published shine-through reproduced |
| D5 | electron cyclotron waves over several passes, full waves for low field and O-X-B conversion | several passes with the wall and O-X-B conversion to the absorbed Bernstein wave on a flat cut-off, energy of single electrons and absorption at the start, rays as GENRAY, current of one pass and of the Bernstein wave. Open: current of several passes, curved layers, time of the breakdown, quantitative experiments | power conserved over all passes, conversion agrees with the analytic efficiency and a published experiment |
| D6 | ion cyclotron heating: minority, second harmonic and three-ion schemes with the tail of fast ions | [full waves](ion-cyclotron-waves.md) in a tokamak with Maxwellians. Minority and second harmonic within 0.3 % of the power of AORSA, three ions not converged. [Tail](ion-cyclotron-tail.md) without width of the orbits, solved together with the wave. Missing: orbits, reactions, a second Fokker-Planck code, stellarators beyond a line, discharges | power split and tail against an open full-wave and Fokker-Planck code and a published discharge |
| D7 | fast ions in the turbulence (N1), electron heat flux (F2), flux rule of stellarators (X6) | fast ions in the linear modes, quasilinear fluxes and steady profiles, no discharge with them compared, their stabilisation by magnetic fluctuations missed by the quasilinear rule, electrons worse than closed laws, stellarators 1.9 | JET discharges with fast-ion stabilisation, profiles of discharges left out |
| D8 | pressure of fast ions, \(p_\parallel\ne p_\perp\), in the equilibrium of the transport, then ideal, resistive and wall modes and islands at its rational surfaces | [anisotropic pressure, growth rates, margins also with a resistive wall and between coils, rational surfaces and islands](steady-plasma.md#stability-of-the-state) of every steady state, with derivatives at held profiles, and a [published discharge with fast ions](stability-benchmarks.md#tftr-supershot-with-beam-ions). Missing: derivatives through transport and bootstrap current, kinetic response of the fast ions | growth rates with derivatives follow from every state of B1 |
| D9 | profiles of each species, current and equilibrium in time from startup to flattop | \(T_e\), \(T_i\) and \(n_e\) [in time](profile-evolution.md) with derivatives, and with the [current](current-diffusion.md). Exact limits, steady state and TORAX passed. Missing: each ion species, rotation, moving equilibrium, derivatives through the current, measured ramp-up and heat pulses | order in time and space measured, each species conserved, published ramp-up and current relaxation |
| D10 | density limits from the evolving profiles with radiation of edge and impurities | [limit](density-limit.md) of the steady profiles with derivatives and time of the collapse. Exact limits and evolution passed. Collapses of W7-X lie between the limits for coronal ions and for ions that stay 10 ms. Missing: other codes, measured impurity content, edge model, transport of the charge states | radiative collapse appears as loss of the steady state, compared with measured limits of tokamaks and stellarators |
| D11 ([EP11 to EP14](prediction-roadmap.md#steps)) | scaling laws and typical ranges below \(10^{19}\) m\(^{-3}\) and 0.5 MW and for larger stellarators, configuration factor only from measures whose trend inside the devices agrees with that [between them](scaling-laws.md#trends-inside-and-between-devices), which the effective ripple fails | laws without data there, factor unknown for devices not built. [Typical ranges](../doc/user/quantities/plasmas.md) and the [error outside of the data](confinement-laws.md#outside-of-the-data) for H-modes of tokamaks done | the interval for a new device holds the scatter between and inside devices and covers devices left out as often as it states, every use outside of the data warns and widens its error |
| D12 | one documented bundle of equilibrium, coils, wall, profiles, launchers and beams for import and export | [bundle with import, export, run and comparison](plasma-bundle.md), each thermal ion a species of the bootstrap current. Open: bootstrap current of STEP against JETTO, ion cyclotron waves, neutron load on meshes, a stellarator through `run` | a bundle written by others runs without code, and its round trip changes nothing |
| D13 | complete discharges without a fitted coefficient | components validated one by one | beam-heated tokamak, D-T discharge, W7-X with waves and with beams, startup of a stellarator, ITER and a stellarator reactor, each with its error budget |
| D14 | [whole discharge](#whole-discharge) from breakdown to ramp-down with every event that can end it | parts for given states, no program that follows one discharge through them | the steps S1 to S8 below |

D1 comes first. D2, D3, D5 to D8 and D11 run side by side. D4 follows D3, D9 follows D2 and D8, D10 follows D9, D12 follows D1, D13 follows
them and D14 is last.

#### Whole discharge

A tokamak or stellarator can fail before it reaches its steady state. One program advances profiles, current, equilibrium, coils and
heating in time, and asks the existing stability and edge models at each step for their margins. An event changes the state, such as the
profiles after a sawtooth crash, or ends the discharge. The teaching model of a tokamak discharge with disruptions stays separate, since its models are
simplified.

| | Step | Exists | Missing | Done when |
|---|---|---|---|---|
| S1 | ramp of current, shape, density and heating, and ramp-down | profiles and current in time (D9), flux of the ramp | sequence of equilibria with free boundary and moving surfaces, currents in coils and wall, ion species, rotation | flux, energy and particles close over the ramp, one published ramp-up of a tokamak and one of a stellarator |
| S2 | breakdown and burn-through | [start with cyclotron waves](cyclotron-start-up.md) | Ohmic breakdown, ionisation and radiation of impurities in the cold plasma | published limits of pressure, loop voltage and wave power |
| S3 | margins along the discharge | ideal, resistive, wall and [vertical](vertical-stability.md) modes of a given state, [density limit](density-limit.md) | automatic evaluation at each step with error and time to the limit | the first limit crossed is the one observed in published discharges, and quiet discharges raise no alarm |
| S4 | radiative collapse | collapse time of evolving profiles | transport of charge states, coupled edge, recovery after less fuelling | collapses of W7-X and of a tokamak in time and density |
| S5 | islands | width and stability of a given state, nonlinear MHD | growth in time with bootstrap and polarisation current, rotation, locking to error fields, islands at the edge of a stellarator that move with the bootstrap current | growth and saturation against nonlinear MHD and a published discharge |
| S6 | sawteeth, transition to H-mode and back, edge-localised modes | height of the [edge barrier](edge-barrier.md) | trigger, crash and recovery of each, heat pulse on the wall | period and lost energy of published discharges |
| S7 | disruption, vertical displacement and quench, loss of a stellarator plasma | [current quench with runaway electrons](disruption-runaways.md) | trigger from S3 to S6, loads on wall and coils | published quench times and runaway currents |
| S8 | control and planning | derivatives of profiles in all inputs and in the shape of the heating | derivatives through current and equilibrium, position and profile control, search for a path that keeps every margin | a planned path beats the given one in the same model and keeps its margins under the uncertainties of the inputs |

S1 and S3 come first, since they give every later step its state and its alarm. S4 and S5 follow for both kinds of device, S6 and S7 for
tokamaks, S2 and S8 last. Events are switched on one at a time, and without them the program equals that of D9.

The state of each model of a discharge at these rungs is on [one page](../doc/user/quantities/confidence.md), gaps first.

An item is done when it passes all four rungs. An undecided comparison is no agreement, and a rung that cannot be climbed is named with its reason.

| Rung | Evidence | Recorded in |
|---|---|---|
| 1 | analytic limits, conservation, measured order of convergence | tests |
| 2 | a second MILCA model with other equations or another discretisation in the common range | [models that check each other](verification-chain.md) |
| 3 | every open-source code that computes the quantity and can be run, same input and definitions | `benchmarks/` with input, version and result |
| 4 | published calculations and measurements that chose no coefficient | [benchmarks](benchmarks.md), [model confidence](model-confidence.md) |

### E. Design, operation and teaching

A student, or anyone else, designs a tokamak or stellarator from a few numbers and learns whether it would work, with which performance, with which error, and what decides it.

| | Work | Missing today | Done when |
|---|---|---|---|
| E1 | engineering as fast algebra with derivatives: peak field and critical current of the conductor, forces and stress of the coils, radial build with blanket and shield, tritium breeding, net electric power, flux swing and pulse length, mass and cost with a wide band | [field and superconductor](magnets.md), [forces, stress and radial build](coil-stress.md) of the coils, [net power, pulse, mass and cost](power-plant.md), [breeding and shielding](shield.md), all with derivatives. Open: a second neutron transport, streaming through gaps, dose of the insulation, ITER's swing within its error, local stress of stellarator coils | published designs of a tokamak and a stellarator reproduced, compared with [PROCESS](https://github.com/ukaea/PROCESS) on the same inputs, breeding with [OpenMC](https://openmc.org) |
| E2 | a device from few numbers: size, field, current and shape of a tokamak, or a public stellarator configuration scaled in size and field | long expert input files | every published device of the examples follows from at most ten numbers, all others are derived and shown with their source |
| E3 | one verdict per criterion, works, marginal, fails or unknown, with its probability and the weakest link | a gain that hides the assumption behind it | the verdicts of known devices are those of history |
| E4 | tested error bars (EP14): past devices entered with their design values and compared with what they reached | bands tested for the scaling laws only | 68 % bands hold 68 % of the results on devices left out, within the statistics |
| E5 | errors of coils, profiles, impurities and wall through the whole chain (B3) | sensitivities of single models | agrees with solved samples, shows the three largest contributions |
| E6 | difference between models as an error of its own, with its cause (EP7, EP12) | ITER has 511 MW by the confinement law and 279 MW by calculated profiles, Stellaris 6880 MW and no burn | every such pair is explained by a named input or process, or called unknown. Calculated profiles narrow the band of a law only where their own error, turbulence included, is smaller on devices left out |
| E7 | course: rebuild ITER and W7-X, change one number, design a device, each step with a calculation by hand. One lesson on Simpson's paradox: the confinement time rises with power over all tokamaks and falls inside each, a fit in ripple over six stellarators gives W7-X 1.5 to 2.7 times its confinement, hence the wide band of a law for a new device | one [teaching discharge](tokamak-limits-course.md) | a student without our help finishes each step with the documentation alone |
| E8 | operation and diagnosis: a virtual discharge with actuators, limits and synthetic measurements, which [TIAGO](https://github.com/itpplasma/tiago) reconstructs with its error | equilibrium reconstruction only | the plasma of the virtual discharge lies in the band of the reconstruction, then the same for an open discharge |
| E9 | documentation in one path from question to answer: one entry per question, each topic in one place, superseded pages deleted | specifications of single models beside the user guide, without a path through them | every page is reached from a question, every example of the guide runs in a test |
| E10 | one command and browser apps of the fast models, same Fortran source as the programs, no installation. One shows the fit over all devices, inside each and the interval for a device left out (EP14), with the distance of an own design from the data | [tokamak limits and operating map](../doc/apps/index.md) with their native numbers, tested on every change | apps on the documentation site give the native numbers in a test on every change |
| E11 | WebAssembly from [ffc](https://github.com/lazy-fortran/ffc) through [fortback](https://github.com/lazy-fortran/fortback), until then LFortran with emscripten | ffc writes WebAssembly from [C source](https://github.com/lazy-fortran/ffc/blob/main/docs/c.md), not yet from Fortran. Missing: that option, procedures for JavaScript, memory and files of its Fortran library without Linux, and the optimising passes of fortback for this target | the apps of E10 built by ffc give the same numbers |

E1 and E10 start now, E2 to E6 follow D1 and D2, E8 follows D9, E7 and E9 follow the programs they describe.

Three limits are part of every answer. No experiment has tested a plasma heated mainly by its own alpha particles. The turbulence of a new stellarator shape is known to
a factor of about 1.9. A result outside of the data of a law is marked as extrapolation.

### Sequence

A, B4, B6, D and E1 can run side by side. C starts where a level 2 result decides between candidates.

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
