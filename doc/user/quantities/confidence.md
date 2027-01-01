---
title: Evidence for the models of a predicted discharge
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->

Every model on the way from launched power and fuel to fusion power and loads has to pass four rungs. [Rules](https://github.com/itpplasma/milca/blob/main/docs/verification-chain.md#evidence-of-a-predicted-discharge).

| Rung | Evidence |
|---|---|
| a | exact limits, conservation |
| b | a second model of MILCA |
| c | other codes, run by us or published |
| d | measurements |

| State | Meaning |
|---|---|
| verified | difference found and explained at most 1 % |
| accepted | difference inside the stated errors, with known cause |
| undecided | errors of one side not stated, or above 1 % without cause. No agreement |
| open | difference larger than the stated errors |
| blocked | cannot be done, reason given |
| missing | no comparison, what it needs is given |

The worst comparison decides a rung. Passed are verified and accepted. All differences are relative.

## Gaps

| Link | Model | Rung | State | Found or needed |
|---|---|---|---|---|
| beam | Fokker-Planck equation of fast ions | a | missing | exact solution: steady distribution of an isotropic source and decay to a Maxwellian, with order of convergence |
| beam | Fokker-Planck equation of fast ions | d | missing | spectra of fast ions: published spectrum of neutral particles or of fast-ion light with the profiles of the discharge |
| wave | dielectric tensor from the distribution function | a | missing | cold plasma and weakly relativistic Maxwellian: test of the tensor in both limits with the order in the temperature |
| wave | dielectric tensor from the distribution function | c | missing | open solver of the hot dispersion relation: roots for electron cyclotron waves at 1 to 20 keV from a second code |
| wave | dielectric tensor from the distribution function | d | missing | absorption of a transmitted wave: published transmission with measured density and temperature, the same data test the rays |
| fuelling | pellet ablation, deposition and drift | b | missing | no second model of ablation or drift |
| fusion | alpha heating with a critical energy | c | missing | open transport or orbit code: power to electrons and ions alone, for equal profiles. Burning profiles against TORAX test only the sum of all sources |
| fusion | fusion cross sections averaged over energies | a | missing | constant astrophysical factor: integral over the Gamow peak in closed form for low temperatures |
| fusion | fusion cross sections averaged over energies | c | missing | evaluated cross sections of an open library: reactivities of all channels from another evaluation with its errors |
| fusion | fusion cross sections averaged over energies | d | missing | measured cross sections: deviation from published points. The fit of Bosch and Hale rests on most of them |
| fusion | fitted reactivity of D-T (Bosch and Hale) | a | missing | low temperature: slope of the fit against the Gamow peak at the lower end of its range |
| fusion | fitted reactivity of D-T (Bosch and Hale) | c | missing | fit in another open code: a fit that does not use the coefficients of Bosch and Hale |
| fusion | fitted reactivity of D-T (Bosch and Hale) | d | missing | thermal neutrons: D-T discharge with measured profiles and the thermal share of the neutrons, error below 10 % |
| fusion | bremsstrahlung law of the profile solver | a | missing | non-relativistic electrons: Gaunt factor of the Born approximation at low temperature |
| fusion | bremsstrahlung law of the profile solver | c | missing | fit in another open code: power density on a grid of temperature and charge |
| fusion | bremsstrahlung law of the profile solver | d | missing | bolometers: discharge without line radiation, and a charge that is not taken from bremsstrahlung |
| transport | drift kinetics in two angles | a | missing | collisional limit without symmetry: flux at high collisionality and the 1/nu regime in closed form on a stellarator surface |
| transport | drift kinetics in two angles | d | missing | bootstrap current and electric field of W7-X: published profiles and equilibrium of a discharge with both measured |
| transport | collisional laws of the profile solver | c | missing | NEO-2 or SFINCS: heat diffusivities over the collisionality in a tokamak and a stellarator |
| transport | collisional laws of the profile solver | d | missing | plasma with little turbulence: ion heat flux after pellets in a stellarator or in an internal barrier, with profiles |
| turbulence | gyrokinetics of a flux tube | d | missing | fluxes of a discharge: nonlinear run with kinetic electrons at measured gradients, fluxes within the error of the gradients |
| current | drift kinetics in one angle | a | missing | banana and collisional limits: current and conductivity with the full collision operator. Limits are tested at one energy only |
| current | drift kinetics in one angle | d | missing | loop voltage and current of a tokamak: published discharge with profiles and equilibrium |
| current | fitted bootstrap current and conductivity | d | missing | current without loop voltage: published discharge with profiles and equilibrium |
| current | diffusion of the current | c | missing | TORAX: current ramp with equal geometry and resistivity |
| current | diffusion of the current | d | missing | relaxation of the current: published internal inductance or safety factor over time with temperature profiles |
| equilibrium | Grad-Shafranov equation | d | missing | magnetic signals of a tokamak: open discharge with coil currents and signals, and pressure and current from other diagnostics |
| equilibrium | nested 3D equilibrium | d | missing | X-ray or magnetic data of a stellarator with pressure: published shift of the axis with profiles and coil currents |
| equilibrium | 3D equilibrium with islands | c | missing | SIESTA or published HINT: equal island and pressure profile. SPEC solves another model, steps of the pressure |
| equilibrium | 3D equilibrium with islands | d | missing | islands of LHD: width over pressure and collisionality. The published islands shrink or grow more than magnetohydrodynamics describes |
| stability | linear ideal MHD in flux coordinates | d | missing | pressure limits of W7-AS and LHD: growth rates at the published pressures. Neither device showed a hard limit, so the limit itself is no test |
| stability | thin resistive wall around a plasma | b | missing | the circuits of the vertical instability with the same wall |
| stability | thin resistive wall around a plasma | d | missing | decay of wall currents: published time constants of a vessel with its geometry and resistance |
| stability | height and width of the pedestal | a | missing | ballooning and peeling limit in closed form: barrier of small width at large aspect ratio |
| stability | height and width of the pedestal | b | missing | not implemented. The ideal modes of the edge exist, the width needs kinetic ballooning modes and measurements |
| stability | nonlinear visco-resistive MHD | a | missing | tearing index of the cylinder: growth rate at high conductivity against the exact index. Checked so far only through reduced MHD |
| stability | nonlinear visco-resistive MHD | d | missing | width of a saturated island: published island with current profile and rotation |
| edge | radiative limit of the edge density | a | missing | balance without transport: density of the fold in closed form for a power law of the radiation |
| edge | radiative limit of the edge density | b | missing | a local density at the edge. The measured law holds for the line average, so both have no common quantity |
| edge | radiative limit of the edge density | c | missing | open edge code: loss of the steady state on a line with equal radiation and transport |
| edge | radiative limit of the edge density | d | missing | limits of tokamaks and stellarators: edge density and temperature at the limit. The public limits are line averages |
| wave | rays of electron cyclotron waves | b | open | dielectric tensor from the distribution function: 9.6 % in absorption of electron cyclotron waves in a hot plasma |
| wave | dielectric tensor from the distribution function | b | open | rays of electron cyclotron waves: 9.6 % in absorption of electron cyclotron waves in a hot plasma |
| fusion | 0-D power balance | b | open | steady profiles of temperature and density: 2.5 % in powers, energy and helium of a steady burning plasma at the same confinement time |
| fusion | 0-D power balance | d | open | JET 42976: 37 % in thermal fusion power |
| fusion | bremsstrahlung law of the profile solver | b | open | bremsstrahlung from cross sections: 0.2 % in bremsstrahlung of electrons at ions. bremsstrahlung from cross sections: 0.2 % in bremsstrahlung with collisions of electrons |
| transport | drift kinetics in two angles | b | open | drift kinetics with moments of the collisions, impurities: 3.7 % in flux of ions and tungsten by the gradients of the ions |
| transport | drift kinetics in two angles | c | open | SFINCS: 0.9 % in parallel current of W7-X, QA and QH fields |
| transport | drift kinetics with moments of the collisions, impurities | b | open | drift kinetics in two angles: 3.7 % in flux of ions and tungsten by the gradients of the ions |
| transport | collisional laws of the profile solver | b | open | drift kinetics in one angle: 14 % in heat diffusivity of ions |
| transport | steady profiles of temperature and density | b | open | 0-D power balance: 2.5 % in powers, energy and helium of a steady burning plasma at the same confinement time |
| current | drift kinetics in one angle | b | open | fitted bootstrap current and conductivity: 8.9 % in bootstrap current of a collisional plasma. fitted bootstrap current and conductivity: 2.7 % in parallel conductivity. collisional laws of the profile solver: 14 % in heat diffusivity of ions |
| current | fitted bootstrap current and conductivity | b | open | drift kinetics in one angle: 8.9 % in bootstrap current of a collisional plasma. drift kinetics in one angle: 2.7 % in parallel conductivity. Coulomb collision operator: 20 % in conductivity without collisions of trapped electrons |
| beam | orbits of guiding centres | c | undecided | SIMPLE, FIRM3D, ESSOS, ASCOT5: 9.6 % in alpha particles lost from the same births within 10 ms |
| beam | beam deposition and slowing down | c | undecided | BEAMS3D: 67 % in shine-through of five beams in a circular tokamak |
| beam | beam deposition and slowing down | d | undecided | JT-60U, 8 points: 55 % in shine-through at 350 keV. JT-60U, 330 keV, 4.5 keV: 35 % in driven current. W7-X, 2 discharges: 50 % in shine-through by calorimetry at 47 and 54 keV |
| wave | rays of electron cyclotron waves | c | undecided | raytrax: 6.0 % in optical depth of six waves in W7-X and a tokamak. TRAVIS, published: 3.8 % in optical depth of the second harmonic O wave in W7-X |
| wave | rays of electron cyclotron waves | d | undecided | TJ-II, 6 points: 75 % in absorbed fraction below 10^19 m^-3. DIII-D, 5 discharges: 170 % in width of the deposition. T-10, 5 points: 66 % in absorbed fraction at 1.1 to 2.3 10^19 m^-3. W7-X, 1 discharge: 50 % in transmission of the second harmonic O wave |
| fuelling | pellet ablation, deposition and drift | c | undecided | PAM, published: 100 % in outward shift of the deposition in five discharges |
| fuelling | pellet ablation, deposition and drift | d | undecided | W7-X and LHD, 874 pellets: 55 % in penetration depth, largest median of four groups |
| fusion | 0-D power balance | c | undecided | design report of ITER, published: 3.3 % in fusion power, energy and temperature at three densities |
| transport | drift kinetics with moments of the collisions, impurities | a | undecided | banana, plateau and collisional limits: 1.1 % in diffusivity and speed of collisional tungsten |
| transport | drift kinetics with moments of the collisions, impurities | c | undecided | SFINCS: 81 % in diffusion and convection of tungsten in W7-X at four electric fields. SFINCS, published: 34 % in diffusion of silicon and tungsten in W7-X |
| transport | steady profiles of temperature and density | c | undecided | TORAX: 0.5 % in temperatures with equal laws |
| transport | steady profiles of temperature and density | d | undecided | 6 tokamak discharges: 95 % in ion temperature at 0.4 of the radius. 3 plasmas of W7-X: 27 % in central temperatures |
| turbulence | gyrokinetics of a flux tube | b | undecided | quasilinear and gyrofluid fluxes: 0.3 % in linear growth rate and frequency of the Cyclone case |
| turbulence | critical gradient from averages along field lines | c | undecided | stella and GENE in W7-X: 35 % in ion heat flux at 0.8 of the radius |
| turbulence | critical gradient from averages along field lines | d | undecided | 3 plasmas of W7-X: 27 % in central temperatures from the profile solver |
| turbulence | quasilinear and gyrofluid fluxes | b | undecided | gyrokinetics of a flux tube: 0.3 % in linear growth rate and frequency of the Cyclone case |
| turbulence | quasilinear and gyrofluid fluxes | c | undecided | nonlinear CGYRO, 43 tokamak runs: 40 % in ion heat flux, rms. nonlinear GX and stella, 13 sets of stellarators: 85 % in ion heat flux of sets left out, rms. GX: 13 % in linear frequency of the Cyclone case with kinetic electrons |
| turbulence | quasilinear and gyrofluid fluxes | d | undecided | 6 tokamak discharges: 65 % in ion temperature at 0.4 of the radius. W7-X: 19 % in confinement time of silicon |
| current | fitted bootstrap current and conductivity | c | undecided | SFINCS, published: 7.9 % in bootstrap current of QA and QH fields |
| equilibrium | nested 3D equilibrium | c | undecided | GVEC, figure-eight stellarator: 3e-5 in field on the edge |
| stability | linear ideal MHD in flux coordinates | b | undecided | second variation of the energy of the 3D equilibrium: 0.9 % in energy of the lowest perturbation |
| stability | linear ideal MHD in flux coordinates | c | undecided | TERPSICHORE: 0.7 % in growth of modes in LHD, W7-X and precise QA. DCON, GPEC.jl: 0.3 % in pressure limit of a tokamak |
| stability | thin resistive wall around a plasma | c | undecided | ThinCurr: 6e-5 in decay times of thin conductors |
| stability | plasma as rigid filaments with circuits | c | undecided | FreeGSNKE 4.0.0: 15 % in growth rate at three elongations |
| stability | plasma as rigid filaments with circuits | d | undecided | TCV, 19 discharges: 57 % in growth rate of the vertical instability |
| stability | height and width of the pedestal | c | undecided | EPED, published: 3.0 % in height for ITER |
| stability | height and width of the pedestal | d | undecided | 4 tokamak discharges: 63 % in height of the edge barrier, largest |
| stability | nonlinear visco-resistive MHD | c | undecided | JOREK: 1.7 % in energy of a saturating tearing mode |
| edge | heat conduction along a field line with radiation | c | undecided | extended-lengyel, integration along the line: 5e-7 in heat flux, density and temperature upstream of 66 states. extended-lengyel, fast solver: 18 % in concentration of the radiator, 66 states |
| edge | heat conduction along a field line with radiation | d | undecided | ASDEX Upgrade and JET, 23 points: 430 % in nitrogen for partial detachment. W7-X, 1 discharge: 83 % in temperature at the target |
| edge | fluid transport in 3D from the axis to the wall | b | undecided | drift kinetics along an open field line: 0.5 % in electron heat flux along a line between two plates. orbits with collisions from the axis to the wall: 1.6 % in particles inside and outside of an X point |
| edge | fluid transport in 3D from the axis to the wall | c | undecided | SOLPS-ITER on TCV-X21, published: 44 % in deviation from all probes over that of the other code |
| edge | fluid transport in 3D from the axis to the wall | d | undecided | TCV-X21: 27 % in largest load of the outer target. TCV-X21: 650 % in largest density at the outer target |
| edge | neutrons on a 3D wall | c | undecided | MCNP, published for three reactors: 16 % in largest wall load |
| scaling | scaling laws of the energy confinement | c | undecided | public least-squares fit with the same constraint: 1.0 % in error on tokamaks left out |
| scaling | scaling laws of the energy confinement | d | undecided | 5 stellarators outside of the fit of ISS95: 57 % in confinement time, rms |
| beam | orbits of guiding centres | d | blocked | alpha particles in a stellarator: no stellarator heated by alpha particles exists, losses of beam ions are not compared yet |
| beam | Fokker-Planck equation of fast ions | c | blocked | ASCOT5: not run for the distribution of slowed down beam ions |
| fusion | alpha heating with a critical energy | d | blocked | plasma heated by its own alpha particles: no discharge in which they dominate |
| transport | drift kinetics with moments of the collisions, impurities | d | blocked | confinement time of silicon in W7-X: turbulence removes silicon more than a hundred times faster there. Needs a plasma with little turbulence |
| edge | neutrons on a 3D wall | d | blocked | wall load of a reactor: no measurement exists |

## State

Number: largest difference among the comparisons that decide the state, with a link to them.

| Link | Model | a | b | c | d | passed |
|---|---|---|---|---|---|---|
| beam | orbits of guiding centres | [verified 5e-6](https://github.com/itpplasma/milca/blob/main/docs/wall-loads.md#checks) | [verified 1e-7](verification.md#fast-particles) | [undecided 9.6 %](https://github.com/itpplasma/milca/blob/main/docs/wall-loads.md#checks) | blocked | 2/4 |
| beam | Fokker-Planck equation of fast ions | missing | [verified 0.2 %](verification.md#fast-particles) | blocked | missing | 1/4 |
| beam | beam deposition and slowing down | [verified 1e-6](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#analytical-limits) | [verified 0.2 %](verification.md#fast-particles) | [undecided 67 %](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-beams3d) | [undecided 55 %](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-experiments) | 2/4 |
| wave | rays of electron cyclotron waves | [accepted 1.0 %](verification.md#waves) | [open 9.6 %](verification.md#waves) | [undecided 6.0 %](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-other-codes) | [undecided 170 %](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-experiments) | 1/4 |
| wave | dielectric tensor from the distribution function | missing | [open 9.6 %](verification.md#waves) | missing | missing | 0/4 |
| fuelling | pellet ablation, deposition and drift | [verified 1e-12](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#limits) | missing | [undecided 100 %](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#measurements) | [undecided 55 %](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#measurements) | 1/4 |
| fusion | alpha heating with a critical energy | [verified 1e-6](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#limits) | [accepted 1.9 %](verification.md#fast-particles) | missing | blocked | 2/4 |
| fusion | 0-D power balance | [verified 2e-4](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#verification) | [open 2.5 %](verification.md#burn-and-power-balance) | [undecided 3.3 %](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#verification) | [open 37 %](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#validation) | 1/4 |
| fusion | fusion cross sections averaged over energies | missing | [accepted 0.8 %](verification.md#burn-and-power-balance) | missing | missing | 1/4 |
| fusion | fitted reactivity of D-T (Bosch and Hale) | missing | [accepted 0.8 %](verification.md#burn-and-power-balance) | missing | missing | 1/4 |
| fusion | bremsstrahlung law of the profile solver | missing | [open 0.2 %](verification.md#burn-and-power-balance) | missing | missing | 0/4 |
| transport | drift kinetics in two angles | missing | [open 3.7 %](verification.md#collisional-transport-and-orbits) | [open 0.9 %](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) | missing | 0/4 |
| transport | drift kinetics with moments of the collisions, impurities | [undecided 1.1 %](verification.md#collisional-transport-and-orbits) | [open 3.7 %](verification.md#collisional-transport-and-orbits) | [undecided 81 %](https://github.com/itpplasma/milca/blob/main/docs/impurity-transport.md#checks) | blocked | 0/4 |
| transport | collisional laws of the profile solver | [accepted 1.5 %](verification.md#collisional-transport-and-orbits) | [open 14 %](verification.md#collisional-transport-and-orbits) | missing | missing | 1/4 |
| transport | steady profiles of temperature and density | [verified 2e-4](verification.md#collisional-transport-and-orbits) | [open 2.5 %](verification.md#burn-and-power-balance) | [undecided 0.5 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#benchmarks) | [undecided 95 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) | 1/4 |
| turbulence | gyrokinetics of a flux tube | [verified 0.2 %](verification.md#turbulence-and-confinement) | [undecided 0.3 %](verification.md#turbulence-and-confinement) | [accepted 6.0 %](https://github.com/itpplasma/milca/blob/main/docs/design-roadmap.md#a-small-work-large-gain) | missing | 2/4 |
| turbulence | critical gradient from averages along field lines | [verified 0.2 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#limits) | [verified 0.2 %](verification.md#turbulence-and-confinement) | [undecided 35 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#benchmarks) | [undecided 27 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) | 2/4 |
| turbulence | quasilinear and gyrofluid fluxes | [verified 0.2 %](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md) | [undecided 0.3 %](verification.md#turbulence-and-confinement) | [undecided 85 %](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md#stellarator-flux-rule) | [undecided 65 %](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) | 1/4 |
| current | drift kinetics in one angle | missing | [open 14 %](verification.md#collisional-transport-and-orbits) | [verified 0.1 %](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) | missing | 1/4 |
| current | fitted bootstrap current and conductivity | [verified 1e-12](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#analytical-limits) | [open 20 %](verification.md#collisional-transport-and-orbits) | [undecided 7.9 %](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) | missing | 1/4 |
| current | diffusion of the current | [verified 2e-5](https://github.com/itpplasma/milca/blob/main/docs/current-diffusion.md#solver) | [verified 6e-5](verification.md#disruptions) | missing | missing | 2/4 |
| equilibrium | Grad-Shafranov equation | [verified 5e-6](verification.md#equilibrium) | [accepted 2.8 %](verification.md#equilibrium) | [verified 3e-4](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md#freegs-comparison) | missing | 3/4 |
| equilibrium | nested 3D equilibrium | [verified 2e-5](verification.md#equilibrium) | [verified 0.1 %](verification.md#equilibrium) | [undecided 3e-5](https://github.com/itpplasma/milca/blob/main/benchmarks/figure-eight/README.md) | missing | 2/4 |
| equilibrium | 3D equilibrium with islands | [verified 1e-4](verification.md#equilibrium) | [accepted 1.0 %](verification.md#equilibrium) | missing | missing | 2/4 |
| stability | linear ideal MHD in flux coordinates | [verified 1e-6](verification.md#stability) | [undecided 0.9 %](verification.md#stability) | [undecided 0.7 %](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md) | missing | 1/4 |
| stability | thin resistive wall around a plasma | [verified 0.6 %](verification.md#stability) | missing | [undecided 6e-5](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#thin-conductors-against-thincurr) | missing | 1/4 |
| stability | plasma as rigid filaments with circuits | [verified 3e-5](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#limits) | [accepted 2.8 %](verification.md#stability) | [undecided 15 %](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#comparison-with-other-calculations) | [undecided 57 %](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#comparison-with-experiments) | 2/4 |
| stability | height and width of the pedestal | missing | missing | [undecided 3.0 %](https://github.com/itpplasma/milca/blob/main/docs/edge-barrier.md#comparison-with-measurements) | [undecided 63 %](https://github.com/itpplasma/milca/blob/main/docs/edge-barrier.md#comparison-with-measurements) | 0/4 |
| stability | nonlinear visco-resistive MHD | missing | [accepted 4.9 %](verification.md#islands-and-nonlinear-magnetohydrodynamics) | [undecided 1.7 %](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#saturation-of-a-tearing-mode) | missing | 1/4 |
| edge | heat conduction along a field line with radiation | [verified 0.2 %](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#limits) | [accepted 31 %](verification.md#edge-and-wall) | [undecided 18 %](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#comparison-with-an-open-code) | [undecided 430 %](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#measurements) | 2/4 |
| edge | fluid transport in 3D from the axis to the wall | [accepted 2.9 %](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#checks) | [undecided 1.6 %](verification.md#collisional-transport-and-orbits) | [undecided 44 %](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#measured-target-load-of-tcv) | [undecided 650 %](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#measured-target-load-of-tcv) | 1/4 |
| edge | radiative limit of the edge density | missing | missing | missing | missing | 0/4 |
| edge | neutrons on a 3D wall | [accepted 3.1 %](verification.md#edge-and-wall) | [accepted 3.0 %](verification.md#edge-and-wall) | [undecided 16 %](https://github.com/itpplasma/milca/blob/main/docs/neutron-load.md#published-reactor-designs) | blocked | 2/4 |
| scaling | scaling laws of the energy confinement | [verified 1e-6](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#program) | [accepted 11 %](verification.md#burn-and-power-balance) | [undecided 1.0 %](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#tokamaks-in-h-mode) | [undecided 57 %](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#stellarators) | 2/4 |

42 of 136 rungs are passed.

## Comparisons

Comparisons of two models are on the page [models that check each other](verification.md).

| Model | Against | Quantity | Found | Stated errors, model and reference | State | Cause or reason | Shared, not checked | Source |
|---|---|---|---|---|---|---|---|---|
| beam deposition and slowing down | BEAMS3D | shine-through of five beams in a circular tokamak | 67 % | not stated, not stated | undecided | largest for 0.010 against 0.006 % shine-through, 4 % or less for the other four | fitted stopping cross section | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-beams3d) |
| beam deposition and slowing down | JT-60U, 8 points | shine-through at 350 keV | 55 % | not stated, not stated | undecided | effective charge printed only as a range |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-experiments) |
| beam deposition and slowing down | JT-60U, 330 keV, 4.5 keV | driven current | 35 % | not stated, not stated | undecided | assumed shape and profiles change the result by 0.45 to 1.3 |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-experiments) |
| Fokker-Planck equation of fast ions | ASCOT5 |  | - | - | blocked | not run for the distribution of slowed down beam ions |  |  |
| orbits of guiding centres | SIMPLE, FIRM3D, ESSOS, ASCOT5 | alpha particles lost from the same births within 10 ms | 9.6 % | not stated, not stated | undecided | chaotic orbits, largest in LHD against ASCOT5 with 1024 births |  | [page](https://github.com/itpplasma/milca/blob/main/docs/wall-loads.md#checks) |
| orbits of guiding centres | alpha particles in a stellarator |  | - | - | blocked | no stellarator heated by alpha particles exists, losses of beam ions are not compared yet |  |  |
| beam deposition and slowing down | uniform plasma | shine-through of three energies | 1e-6 | 1e-6, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#analytical-limits) `neutral_beam` |
| beam deposition and slowing down | W7-X, 2 discharges | shine-through by calorimetry at 47 and 54 keV | 50 % | not stated, not stated | undecided | equilibrium of another discharge, density changes during the pulse |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#comparison-with-experiments) |
| orbits of guiding centres | constants of motion in a symmetric field, 400 births | loss of each particle and angle where it leaves | 5e-6 | 5e-5, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/wall-loads.md#checks) `boozer_mc_invariants` |
| rays of electron cyclotron waves | raytrax | optical depth of six waves in W7-X and a tokamak | 6.0 % | not stated, not stated | undecided | hot polarisation with the energy flux of the cold wave in raytrax |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-other-codes) |
| rays of electron cyclotron waves | TRAVIS, published | optical depth of the second harmonic O wave in W7-X | 3.8 % | not stated, not stated | undecided | equilibrium behind the reference differs |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-other-codes) |
| rays of electron cyclotron waves | TJ-II, 6 points | absorbed fraction below 10^19 m^-3 | 75 % | not stated, not stated | undecided | absorbed power inferred with a transport model, temperature from the text |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-experiments) |
| rays of electron cyclotron waves | DIII-D, 5 discharges | width of the deposition | 170 % | not stated, not stated | undecided | scattering at the density fluctuations of the edge |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-experiments) |
| rays of electron cyclotron waves | T-10, 5 points | absorbed fraction at 1.1 to 2.3 10^19 m^-3 | 66 % | not stated, not stated | undecided | absorbed power inferred with a transport model, temperature from the text |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-experiments) |
| rays of electron cyclotron waves | W7-X, 1 discharge | transmission of the second harmonic O wave | 50 % | not stated, not stated | undecided | refraction and coupling to the horn are part of the signal |  | [page](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md#comparison-with-experiments) |
| pellet ablation, deposition and drift | constant plasma | atoms left along the path | 1e-12 | 1e-12, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#limits) `pellet` |
| pellet ablation, deposition and drift | PAM, published | outward shift of the deposition in five discharges | 100 % | not stated, not stated | undecided | two of five show no shift in the mean label |  | [page](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#measurements) |
| pellet ablation, deposition and drift | W7-X and LHD, 874 pellets | penetration depth, largest median of four groups | 55 % | not stated, not stated | undecided | fast ions above 5 % of the energy |  | [page](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md#measurements) |
| 0-D power balance | JET 42976 | thermal fusion power | 37 % | 26 %, 8.0 % | open | error of the given central temperature |  | [page](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#validation) |
| 0-D power balance | JET 42982 | stored energy | 9.5 % | not stated, not stated | undecided | law of confinement |  | [page](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#validation) |
| alpha heating with a critical energy | plasma heated by its own alpha particles |  | - | - | blocked | no discharge in which they dominate |  |  |
| 0-D power balance | ignition without profiles | product of density and confinement time | 2e-4 | 0.1 %, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#verification) `operating_map` |
| 0-D power balance | design report of ITER, published | fusion power, energy and temperature at three densities | 3.3 % | not stated, not stated | undecided | profiles of the report are not given | confinement law, helium content | [page](https://github.com/itpplasma/milca/blob/main/docs/operating-map.md#verification) `operating_map` |
| alpha heating with a critical energy | flat profiles | share of the alpha power to the ions | 1e-6 | 1e-6, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#limits) `profile_transport_sources` |
| drift kinetics in two angles | SFINCS | parallel current of W7-X, QA and QH fields | 0.9 % | 0.2 %, 0.6 % | open |  | equilibrium, Coulomb logarithm | [page](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) |
| steady profiles of temperature and density | TORAX | temperatures with equal laws | 0.5 % | not stated, not stated | undecided |  | transport law | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#benchmarks) |
| steady profiles of temperature and density | 6 tokamak discharges | ion temperature at 0.4 of the radius | 95 % | not stated, not stated | undecided | rotation, fast ions and the ratio of the temperatures |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) |
| steady profiles of temperature and density | 3 plasmas of W7-X | central temperatures | 27 % | not stated, not stated | undecided | flux rule of stellarators |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) |
| drift kinetics in two angles | DKES, NEO-2 and Monte Carlo, published | diffusion at one energy with electric field in W7-X, over the largest of the other codes | 18 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/ambipolar-electric-field.md#monoenergetic-benchmark-w7-x-standard-configuration) |
| drift kinetics with moments of the collisions, impurities | SFINCS | diffusion and convection of tungsten in W7-X at four electric fields | 81 % | not stated, not stated | undecided | field particles in Legendre degrees above 1 are left out, their share is not shown |  | [page](https://github.com/itpplasma/milca/blob/main/docs/impurity-transport.md#checks) |
| drift kinetics with moments of the collisions, impurities | SFINCS, published | diffusion of silicon and tungsten in W7-X | 34 % | not stated, not stated | undecided | Coulomb logarithms explain 20 of 34 %, the rest is open |  | [page](https://github.com/itpplasma/milca/blob/main/docs/impurity-transport.md#checks) |
| drift kinetics with moments of the collisions, impurities | confinement time of silicon in W7-X |  | - | - | blocked | turbulence removes silicon more than a hundred times faster there. Needs a plasma with little turbulence |  |  |
| gyrokinetics of a flux tube | GX | nonlinear ion heat flux of the Cyclone case | 6.0 % | 3.0 %, 11 % | accepted | statistical error of GX |  | [page](https://github.com/itpplasma/milca/blob/main/docs/design-roadmap.md#a-small-work-large-gain) |
| quasilinear and gyrofluid fluxes | nonlinear CGYRO, 43 tokamak runs | ion heat flux, rms | 40 % | not stated, not stated | undecided | saturation rule, its constant is fitted to these runs |  | [page](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md#turbulent-fluxes) |
| quasilinear and gyrofluid fluxes | nonlinear GX and stella, 13 sets of stellarators | ion heat flux of sets left out, rms | 85 % | not stated, not stated | undecided | saturation rule |  | [page](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md#stellarator-flux-rule) |
| critical gradient from averages along field lines | stella and GENE in W7-X | ion heat flux at 0.8 of the radius | 35 % | not stated, not stated | undecided | stiffness fitted to other runs |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#benchmarks) |
| critical gradient from averages along field lines | threshold at large stiffness | temperatures and electron heat flux | 0.2 % | 0.3 %, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#limits) `itg_lines_fluxes` |
| critical gradient from averages along field lines | 3 plasmas of W7-X | central temperatures from the profile solver | 27 % | not stated, not stated | undecided |  | given density and temperature at the edge | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) |
| quasilinear and gyrofluid fluxes | straight field line | response to a parallel flow with shear | 0.2 % | 1.0 %, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md) `gk_line` |
| quasilinear and gyrofluid fluxes | GX | linear frequency of the Cyclone case with kinetic electrons | 13 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/gyrokinetics.md) |
| quasilinear and gyrofluid fluxes | 6 tokamak discharges | ion temperature at 0.4 of the radius | 65 % | not stated, not stated | undecided | fast ions are missing, without JET 0.20 |  | [page](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#measurements) |
| quasilinear and gyrofluid fluxes | W7-X | confinement time of silicon | 19 % | not stated, not stated | undecided | heat of the modes is not that of the discharge at all radii |  | [page](https://github.com/itpplasma/milca/blob/main/docs/impurity-transport.md#checks) |
| fitted bootstrap current and conductivity | SFINCS, published | bootstrap current of QA and QH fields | 7.9 % | not stated, not stated | undecided | fit |  | [page](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) |
| drift kinetics in one angle | NEO-2 | parallel current of a tokamak | 0.1 % | 0.3 %, 0.1 % | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2) |
| fitted bootstrap current and conductivity | all electrons trapped, no collisions | coefficient of the density gradient | 1e-12 | 1e-9, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md#analytical-limits) `neutral_beam` |
| diffusion of the current | cylinder with uniform resistivity | decay rates at held voltage and held current | 2e-5 | 1e-4, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/current-diffusion.md#solver) `current_diffusion_cylinder` |
| nested 3D equilibrium | GVEC, figure-eight stellarator | field on the edge | 3e-5 | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/benchmarks/figure-eight/README.md) |
| Grad-Shafranov equation | FreeGS 0.8.2 | flux, safety factor, \(\beta_p\) and \(l_i\) of the free-boundary test tokamak | 3e-4 | 5e-4, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md#freegs-comparison) |
| linear ideal MHD in flux coordinates | TERPSICHORE | growth of modes in LHD, W7-X and precise QA | 0.7 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md) |
| linear ideal MHD in flux coordinates | DCON, GPEC.jl | pressure limit of a tokamak | 0.3 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl) |
| nonlinear visco-resistive MHD | JOREK | energy of a saturating tearing mode | 1.7 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#saturation-of-a-tearing-mode) |
| thin resistive wall around a plasma | ThinCurr | decay times of thin conductors | 6e-5 | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#thin-conductors-against-thincurr) |
| height and width of the pedestal | EPED, published | height for ITER | 3.0 % | not stated, not stated | undecided |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/edge-barrier.md#comparison-with-measurements) |
| height and width of the pedestal | 4 tokamak discharges | height of the edge barrier, largest | 63 % | not stated, not stated | undecided | not explained, the band of the inputs holds one of the four |  | [page](https://github.com/itpplasma/milca/blob/main/docs/edge-barrier.md#comparison-with-measurements) |
| plasma as rigid filaments with circuits | TCV, 19 discharges | growth rate of the vertical instability | 57 % | not stated, not stated | undecided | assumed internal inductance, negative triangularity |  | [page](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#comparison-with-experiments) |
| plasma as rigid filaments with circuits | straight ellipse of uniform current | destabilising force of a rigid and a deforming current | 3e-5 | 1e-4, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#limits) `vertical_circuits_ellipse` |
| plasma as rigid filaments with circuits | FreeGSNKE 4.0.0 | growth rate at three elongations | 15 % | not stated, not stated | undecided | deformation of the plasma, the force agrees within 0.1 % | conductors | [page](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md#comparison-with-other-calculations) |
| fluid transport in 3D from the axis to the wall | SOLPS-ITER on TCV-X21, published | deviation from all probes over that of the other code | 44 % | not stated, not stated | undecided | profiles of the targets too wide | transport coefficients | [page](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#measured-target-load-of-tcv) |
| fluid transport in 3D from the axis to the wall | TCV-X21 | largest load of the outer target | 27 % | not stated, not stated | undecided | assumed recycling |  | [page](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#measured-target-load-of-tcv) |
| heat conduction along a field line with radiation | ASDEX Upgrade and JET, 23 points | nitrogen for partial detachment | 430 % | not stated, not stated | undecided | width of the heat flux at high density |  | [page](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#measurements) |
| neutrons on a 3D wall | OpenMC 0.16.0 | largest wall load of a tokamak | 0.1 % | 0.2 %, 0.1 % | verified |  | triangulated wall, emission | [page](https://github.com/itpplasma/milca/blob/main/docs/neutron-load.md#comparison-with-monte-carlo) |
| neutrons on a 3D wall | OpenMC 0.16.0 | largest wall load of ARIES-CS | 0.3 % | 3.0 %, 0.1 % | accepted | number of points in the integral over the plasma | triangulated wall, emission | [page](https://github.com/itpplasma/milca/blob/main/docs/neutron-load.md#comparison-with-monte-carlo) |
| neutrons on a 3D wall | MCNP, published for three reactors | largest wall load | 16 % | not stated, not stated | undecided | walls and emission read from figures |  | [page](https://github.com/itpplasma/milca/blob/main/docs/neutron-load.md#published-reactor-designs) |
| neutrons on a 3D wall | wall load of a reactor |  | - | - | blocked | no measurement exists |  |  |
| heat conduction along a field line with radiation | conduction alone with a cold target | temperatures upstream and at the target | 0.2 % | 0.2 %, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#limits) `divertor_detachment` |
| heat conduction along a field line with radiation | extended-lengyel, integration along the line | heat flux, density and temperature upstream of 66 states | 5e-7 | not stated, not stated | undecided |  | cooling rates, losses of the layer | [page](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#comparison-with-an-open-code) |
| heat conduction along a field line with radiation | extended-lengyel, fast solver | concentration of the radiator, 66 states | 18 % | not stated, not stated | undecided | its temperatures come from conduction without radiation. With ours 0.6 % remain |  | [page](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#comparison-with-an-open-code) |
| heat conduction along a field line with radiation | W7-X, 1 discharge | temperature at the target | 83 % | not stated, not stated | undecided | loss of momentum between opposite flows in the island is missing |  | [page](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md#measurements) |
| fluid transport in 3D from the axis to the wall | isothermal flow between two plates | density and Mach number | 2.9 % | 2.9 %, 0 | accepted | step along the line, orders 0.8 and 0.75 |  | [page](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#checks) |
| fluid transport in 3D from the axis to the wall | TCV-X21 | largest density at the outer target | 650 % | not stated, not stated | undecided | fluid atoms without molecules, assumed recycling |  | [page](https://github.com/itpplasma/milca/blob/main/docs/transport-3d.md#measured-target-load-of-tcv) |
| scaling laws of the energy confinement | public least-squares fit with the same constraint | error on tokamaks left out | 1.0 % | not stated, not stated | undecided |  | database | [page](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#tokamaks-in-h-mode) |
| scaling laws of the energy confinement | 18 tokamaks, each left out | rms error of the confinement time over the predicted error | 10 % | 17 %, 0 | accepted | sampling error of an rms over 18 devices. One of them, TCV with 11 rows, lies 3.2 predicted errors below |  | [page](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#tokamaks-in-h-mode) |
| scaling laws of the energy confinement | 5 stellarators outside of the fit of ISS95 | confinement time, rms | 57 % | not stated, not stated | undecided | differences between configurations, which no published factor predicts |  | [page](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#stellarators) |
| scaling laws of the energy confinement | balanced design | variances inside and between devices | 1e-6 | 1e-6, 0 | verified |  |  | [page](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md#program) `scaling_law` |
