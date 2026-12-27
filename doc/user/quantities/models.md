---
title: Use and limits of the models
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->

## ideal energy, comparison theorems: what is proven on ideal stability at low collisionality

- **Used because:** For equal displacements the potential energies obey dW ideal <= dW kinetic <= dW double adiabatic. If the ideal energy is positive for all displacements, the collisionless plasma is stable. Kruskal and Oberman, Rosenbluth and Rostoker, extended by Cerfon and Freidberg
- **Limited by** theory: static, isotropic equilibrium, small gyroradius, no resistivity, no fast ions
- **Disagreement:** Rotation, E x B flow and resonances at finite frequency are outside of the theorem. The wall mode shows their effect
- **Next:** kinetic energy principle with rotation evaluated in three-dimensional equilibria, compared with the ideal limit

## ideal magnetohydrodynamics without collisions: what is argued on ideal stability at low collisionality

- **Used because:** The parallel momentum and the energy equation are wrong, the perpendicular momentum equation and Ohm law hold for small gyroradius without collisions. Unstable motions avoid compression, and without compression the wrong equations drop out. Equality of the marginal points needs field lines that are not closed and kinetic terms that stay small
- **Limited by** theory: closure along the field lines
- **Disagreement:** For toroidal ergodic fields the theorem gives only a lower bound: trapped particles add a positive energy that stays finite at zero frequency
- **Next:** size of the trapped-particle term for typical ballooning and kink displacements in tokamaks and stellarators

## ideal stability against experiment: what is only observed on ideal stability

- **Used because:** Ideal calculations match the current limit, the limit with an ideal wall within 10 % in DIII-D and the pedestal height within 13 %. Growth rates are not covered by the theorems
- **Limited by** experiment: profiles near the limit, inputs: current profile
- **Disagreement:** Islands stop long pulses below the ideal limit. LHD and W7-AS operate where local criteria are violated
- **Next:** database of measured onset against calculated margin with errors of the reconstruction

## compressible ideal modes: growth rates and adiabatic index

- **Used because:** Marginal points of ergodic systems do not contain the index because the minimising motion is incompressible
- **Limited by** theory: results that depend on the adiabatic index are unreliable
- **Disagreement:** Continuum gaps, sound damping and modes with closed lines depend on it. The interchange limit of the Z pinch differs by 5 to 31 %
- **Next:** drift-kinetic response along the field instead of the adiabatic law

## visco-resistive magnetohydrodynamics: resistive layers at low collisionality

- **Used because:** The reconnected flux grows slowly after the island exceeds the layer. Then only the flux average of the resistivity enters, which neoclassical theory gives, and the layer is forgotten
- **Limited by** theory: collisional Ohm law in layers below the ion gyroradius and within a mean free path much longer than the device
- **Disagreement:** Penetration, onset and crash depend on the layer. One-fluid, two-fluid and kinetic layers differ in the rotation of the resonance
- **Next:** drift-kinetic layer response with measured rotation in one benchmark case for all models

## magnetohydrodynamics: simulations at a Lundquist number below that of the experiment

- **Used because:** Ideal growth, saturated widths and force balance on slow scales depend weakly on S
- **Limited by** numerics: sheet width falls as a power -1/3 to -1/2 of S, cost in three dimensions rises at least with its inverse per direction
- **Disagreement:** Linear growth has exponents -1/3 to -5/6, a crash with a resistive sheet -1/2, above S = 4e4 the sheet breaks up and the rate no longer depends on S. Raising the resistivity across this value changes the mechanism
- **Next:** scan of S over two decades around the used value, reported with every result

## regressions over many devices: thresholds of error fields and edge mode suppression

- **Used because:** The ideal response removes most of the difference between coil sets, so an overlap field is a better regressor than the vacuum field, [Paul 2017](https://doi.org/10.1088/1741-4326/aa7fa4)
- **Limited by** experiment: size range up to 3 m, theory: rotation missing in the fit
- **Disagreement:** Size exponents violate collisional similarity, 0.10 against -0.25 for n = 1 and 1.46 against 0.24 for n = 2. The suppression fit explains 20 % of the variance
- **Next:** threshold in JT-60SA and one fit with the similarity constraint and rotation

## equilibria with islands: pressure limit of stellarators

- **Used because:** Local linear limits are crossed without collapse, so the limit is the loss of surfaces and confinement
- **Limited by** experiment: no device was pushed to the limit with enough power
- **Disagreement:** The estimate from the shift varies by a factor 6 between fixed current and fixed transform
- **Next:** W7-X at beta 4 to 5 % with measured edge topology

## neoclassical transport: lower bound of transport

- **Used because:** neoclassical losses exist in every plasma and give an upper bound of confinement, which decides between stellarator fields, [Kuczynski 2024](https://doi.org/10.1088/1741-4326/ad2d3b), [Matsuoka 2015](https://doi.org/10.1063/1.4923434), [Huang 2017](https://doi.org/10.1063/1.4975611), [Velasco 2009](https://doi.org/10.1063/1.3126583) against
- **Limited by** theory: turbulence adds an unknown multiple, 1 to 10 in the ion channel
- **Disagreement:** W7-X profiles are flat where the theory predicts hollow density
- **Next:** ion power balance with suppressed turbulence in two stellarator configurations of different effective ripple and equal profiles

## neoclassical transport: local transport in one radial coordinate

- **Used because:** fast, and exact in the limit of small orbits. Outside root transitions of W7-X local and global fields agree, [Kuczynski 2024](https://doi.org/10.1088/1741-4326/ad2d3b), [Matsuoka 2015](https://doi.org/10.1063/1.4923434), [Huang 2017](https://doi.org/10.1063/1.4975611), [Velasco 2009](https://doi.org/10.1063/1.3126583) against
- **Limited by** theory: assumes orbits thinner than gradient lengths, one field per surface and no exchange between surfaces
- **Disagreement:** electron root, impurity hole, magnetic axis and pedestal are outside its range
- **Next:** heat flux and field measured across a root transition, compared with one local and one global calculation at equal inputs

## drift kinetics with finite orbit width: guiding centres in the full geometry

- **Used because:** follows wide orbits, islands, stochastic regions and the edge without flux surfaces. GORILLA conserves energy, magnetic moment and phase-space volume in general fields, [Fujita 2021](https://doi.org/10.1088/1741-4326/ac0e72), [Schatzlmayr 2025](https://doi.org/10.1088/1361-6587/add0df), [Eder 2020](https://doi.org/10.1063/5.0022117), [Collins 2016](https://doi.org/10.1103/physrevlett.116.095001)
- **Limited by** inputs: electric field, sources and boundary conditions must come from the same calculation
- **Next:** self-consistent electric field from GORILLA orbits in a field with islands, compared with EUTERPE or FORTEC-3D on nested surfaces first and with probe data second

## drift kinetics with finite orbit width: validation of global models

- **Used because:** global codes agree with each other, GT5D with FORTEC-3D, and qualitatively with the impurity hole of LHD, [Fujita 2021](https://doi.org/10.1088/1741-4326/ac0e72), [Schatzlmayr 2025](https://doi.org/10.1088/1361-6587/add0df), [Eder 2020](https://doi.org/10.1063/5.0022117), [Collins 2016](https://doi.org/10.1103/physrevlett.116.095001)
- **Limited by** experiment: no measurement separates finite orbit width from sources and turbulence
- **Next:** electric field across the transition layer of W7-X by reflectometry at three values of the gyroradius

## bounce-averaged drift kinetics: torque compared with experiments

- **Used because:** codes agree with each other at equal field. The torque is correct for the given field, and the comparison tests mainly the plasma response, [Wang 2014](https://doi.org/10.1063/1.4869251), [Satake 2013](https://doi.org/10.1088/0029-5515/53/11/113033), [Honda 2014](https://doi.org/10.1088/0029-5515/54/11/114005)
- **Limited by** inputs: field in the plasma enters squared, so 40 % error in the field gives a factor 2 in the torque
- **Disagreement:** JET factors 0.1 to 10 with the choice of field and regime, EAST 2.75, JET 4
- **Next:** measured displacement of several flux surfaces and measured electric field in the same discharge, torque from a coil modulation, then all codes on this case

## bounce-averaged drift kinetics: measured torque

- **Used because:** momentum transport is assumed unchanged by the applied field, [Wang 2014](https://doi.org/10.1063/1.4869251), [Satake 2013](https://doi.org/10.1088/0029-5515/53/11/113033), [Honda 2014](https://doi.org/10.1088/0029-5515/54/11/114005)
- **Limited by** experiment: the measured torque is itself a result of a transport model with fitted diffusivity and pinch
- **Next:** modulated field and modulated beams in one discharge, both analysed with full uncertainty of the momentum transport

## regression over experiments: rotation of reactors

- **Used because:** without beams the rotation follows from intrinsic torque, ripple torque and offset, each uncertain by a factor 2 or more, [Paul 2017](https://doi.org/10.1088/1741-4326/aa7fa4)
- **Limited by** experiment: exponent of the gyroradius of the intrinsic torque known to +- 0.8, one device
- **Next:** intrinsic torque in matched discharges of three tokamaks of different size

## gyrokinetics: fluxes of the tokamak core

- **Used because:** Small parameters rho_* and fluctuation level are well satisfied in the core. Predicted profiles at given heating are insensitive to the stiffness., [Hoefler 2025](https://doi.org/10.1038/s41467-025-56997-2), [Holland 2013](https://doi.org/10.1088/0029-5515/53/8/083027) against, [Howard 2016](https://doi.org/10.1088/0029-5515/56/1/014004)
- **Limited by** inputs: gradients are known to 10 to 15 % and enter the flux with a power near 5
- **Disagreement:** Measured and calculated flux differ by up to a factor of 2 in electron heating scans.
- **Next:** Profile prediction from the sources for blind discharges on several devices, with fluctuations compared at the same time

## gyrokinetics: profiles of stellarators

- **Used because:** The equations are those of the tokamak. The field varies on the surface, so flux tubes differ and zonal flows damp otherwise., [GENE-KNOSOS-Tango 2025](https://doi.org/10.48550/arXiv.2503.08943), [Goodman 2024](https://doi.org/10.1103/PRXEnergy.3.023010), [Wilms 2024](https://doi.org/10.1088/1741-4326/ad6675)
- **Limited by** experiment: a handful of W7-X discharges with edge values taken from the measurement
- **Disagreement:** Adiabatic electrons give wrong zonal flows and too low ion heat flux.
- **Next:** Blind prediction of W7-X profiles with the edge predicted as well, and of a second stellarator

## gyrokinetics: local limit and one-dimensional diffusion

- **Used because:** Reactors have small rho_*, where the local limit holds best outside barriers and the edge., [Politzer 2000](https://doi.org/10.1103/physrevlett.84.1192), [Rodriguez-Fernandez 2018](https://doi.org/10.1103/physrevlett.120.075001), [McMillan 2010](https://doi.org/10.1103/physrevlett.105.155001), [Banon Navarro 2023](https://doi.org/10.1088/1741-4326/acc3af)
- **Limited by** theory: gradient regions are only 10 to 100 gyroradii wide in present devices
- **Disagreement:** Avalanches and spreading carry heat into stable regions. Fast cold pulses, once taken as proof of nonlocal transport, follow from a local model.
- **Next:** Global simulations with kinetic electrons at the rho_* of present devices and reactors at equal other numbers

## gyrokinetics: pressure and fast ions

- **Used because:** Pressure below the ballooning threshold weakens ion temperature gradient turbulence in tokamaks., [Mulholland 2023](https://doi.org/10.1103/physrevlett.131.185101), [Citrin 2013](https://doi.org/10.1103/physrevlett.111.155001), [Di Siena 2020](https://doi.org/10.1103/PhysRevLett.125.105002)
- **Limited by** numerics: runs near the kinetic ballooning limit do not saturate reliably
- **Disagreement:** In W7-X the heat flux rises from beta of 1 %, below the limit of ideal modes at 3 %. In JET fast ions lower the flux.
- **Next:** Beta scan of W7-X with ion heating, beta scans in tokamaks with fluctuation data

## gyrofluid: quasilinear fluxes of TGLF and QuaLiKiz

- **Used because:** Weights from linear modes hold for weak turbulence, and the fit carries the rest. Predictive runs of a full discharge become possible., [Staebler 2021](https://doi.org/10.1088/1741-4326/ac243a), [Citrin 2017](https://doi.org/10.1088/1361-6587/aa8aeb), [Holland 2013](https://doi.org/10.1088/0029-5515/53/8/083027), [Staebler 2024](https://doi.org/10.1088/1741-4326/ad5a1b), [Kinsey 2008](https://doi.org/10.1063/1.2889008)
- **Limited by** theory: saturation level is fitted to nonlinear runs
- **Disagreement:** Error against the simulations 16 % for energy and 34 % for particle fluxes in the last fit, above 50 % in the version before.
- **Next:** Fit and test on separate sets of nonlinear runs, stellarator geometry included

## macro transport: integrated modelling against scaling laws

- **Used because:** Engineering inputs as for a scaling law, transport from physics and few empirical parts., [Luda 2021](https://doi.org/10.1088/1741-4326/ac3293), [FUSE 2024](https://doi.org/10.48550/arXiv.2409.05894), [Howard 2025](https://doi.org/10.1088/1741-4326/ad8804)
- **Limited by** inputs: pedestal, edge and radiation are partly empirical
- **Disagreement:** The model with 5.8 % error was built and tested on the same tokamak.
- **Next:** The same model without change on devices not used for its empirical parts, including large ones

## surrogates: neural networks for quasilinear fluxes

- **Used because:** Error against the parent is smaller than that of the parent against nonlinear runs., [TGLF-WINN 2025](https://doi.org/10.48550/arXiv.2509.07024), [van de Plassche 2020](https://doi.org/10.1063/1.5134126), [Rodriguez-Fernandez 2022a](https://doi.org/10.1088/1741-4326/ac64b2)
- **Limited by** theory: parent model
- **Disagreement:** A network beats a scaling law by 10 percentage points on one device and says nothing on others.
- **Next:** Networks trained on nonlinear runs with an error estimate outside the training range

## regressions: causes behind the exponents

- **Used because:** A law predicts devices like those in the data. It does not tell the effect of one actuator., [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Kaye 2007](https://doi.org/10.1088/0029-5515/47/7/001)
- **Limited by** experiment: current, field and size vary together between devices, and a hidden variable that acts on inputs and result biases the exponents
- **Disagreement:** Beta exponent -0.90 in the law and 0.0 in JET and DIII-D scans. The confinement time contains the power, whose error alone creates degradation.
- **Next:** Equal single-actuator scans at fixed other numbers in several devices, then a fit of scans and database together

## regressions: prediction of a new device

- **Used because:** Similarity limits the exponents. JET to ITER is mainly a step in rho_*., [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91), [Petty 2008](https://doi.org/10.1063/1.2961043)
- **Limited by** experiment: largest device 3 m, ITER 6 m, reactor 9 m
- **Disagreement:** ITER from the same database: 2.5, 2.6, 2.9, 3.1 and 4.1 s, depending on method and subset.
- **Next:** Devices left out of the fit as the measure of error, large devices last

## regressions: one law for all configurations

- **Used because:** Turbulence limits all optimised devices, so size, field and power act alike., [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb), [Preuss 1999](https://doi.org/10.1088/0029-5515/39/7/302)
- **Limited by** inputs: factor per configuration absorbs unknown physics
- **Disagreement:** W7-X reaches 0.7 to 0.8 of ISS04 with gas and 1.3 after pellets, with the same field.
- **Next:** Configuration scans in W7-X at equal density profile, factor replaced by calculated geometry

## fluid models of the scrape-off layer: transport codes with fitted cross-field coefficients

- **Used because:** parallel physics, atomic physics and geometry are well described, so trends and margins are usable
- **Limited by** theory: no predictive law for the cross-field transport
- **Disagreement:** upstream profiles fitted, neutral pressure and Balmer light missed by the same run on ASDEX Upgrade
- **Next:** heat flux width of a device at high poloidal field and large size, ITER at 15 MA, with the turbulence parameter measured

## fluid turbulence at the edge: use at low collisionality

- **Used because:** the only affordable approach with divertor geometry
- **Limited by** theory: collisional closure outside its range in the pedestal, near the separatrix marginal
- **Disagreement:** good agreement at the midplane and poor agreement at the divertor in TCV-X21
- **Next:** the same case with neutrals, measured power and physical conductivities, repeated in a second device

## sheath and two-point relations: use beyond stationary one-dimensional flow

- **Used because:** conservation laws, so errors stay visible in the loss factors
- **Limited by** inputs: heat flux width enters the target temperature to the second power
- **Disagreement:** losses of momentum and power are fitted factors, which carry the physics of detachment
- **Next:** loss factors measured along one flux tube at reactor heat flux

## density limits: one number for several mechanisms

- **Used because:** a boundary for planning, not a prediction of disruptions, [Paul 2017](https://doi.org/10.1088/1741-4326/aa7fa4)
- **Limited by** theory: radiation, turbulence and ballooning limits compete
- **Disagreement:** the limit was exceeded up to tenfold on MST and 1.3 to 1.65 fold on EAST and DIII-D
- **Next:** power scan at fixed current in a large device with metal wall, density, temperature and impurities measured at the edge

## threshold of the H-mode: extrapolation by regression

- **Used because:** a band from several fits with the divertor factor as free choice, [Paul 2017](https://doi.org/10.1088/1741-4326/aa7fa4)
- **Limited by** theory: no accepted criterion for the transition
- **Disagreement:** fits of equal quality differ by a factor 2 for ITER, by 3.5 with the divertor factor
- **Next:** threshold in ITER hydrogen and deuterium plasmas, and a test with one divertor changed on a single device

## width of the heat flux: one variable over six devices

- **Used because:** the lower end of the range is safe for a design, [Paul 2017](https://doi.org/10.1088/1741-4326/aa7fa4)
- **Limited by** theory: drift or turbulence as cause
- **Disagreement:** codes validated on the same devices give six times the width for ITER
- **Next:** infrared thermography at 10 MA or more at low and high separatrix density

## pedestal limits: ideal stability with a diamagnetic threshold

- **Used because:** both limits are calculable and the product is tested on several devices
- **Limited by** inputs: pedestal density and separatrix density are given, not predicted
- **Disagreement:** high gas puff with metal walls and small modes end below the limit
- **Next:** prediction before the experiment with density from a model as well

## radiative density limit of stellarators: edge impurity content as fit parameter

- **Used because:** the weak power -0.4 of the impurity makes the scaling usable, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf)
- **Limited by** inputs: impurity fraction and radiation constant cannot be separated
- **Disagreement:** stable detached plasmas above the limit in W7-X
- **Next:** impurity density in the radiating zone measured together with a power scan

## atomic and surface data: clean surfaces and coronal ions

- **Used because:** errors of 20 to 50 percent are small beside those of the plasma
- **Limited by** inputs: charge state, roughness, mixed layers
- **Disagreement:** spectroscopic erosion and samples differ by the redeposited share
- **Next:** erosion measured gross and net on the same tile

## island divertor: three-dimensional transport codes with constant coefficients

- **Used because:** long field lines make cross-field losses compete with conduction, which only a code resolves
- **Limited by** theory: cross-field transport and drifts
- **Disagreement:** measured heat flux width and wetted area need fitted coefficients per configuration
- **Next:** drifts and island currents included and tested in both field directions

## zero-dimensional power balance: fusion power and gain of a planned device

- **Used because:** one design needs thousands of evaluations, and the errors of density limit, confinement and composition exceed those of the averages, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf)
- **Limited by** inputs: confinement and profiles are prescribed
- **Disagreement:** five validated turbulence models give 1.6 to 3.0 GW for one EU-DEMO design
- **Next:** measured profiles and gain in SPARC and ITER, until then a band from the turbulence models

## systems codes such as PROCESS: net electric power of a plant

- **Used because:** consistent geometry and power flows in one calculation. Two implementations of the coil model differ by 4 percent in the peak field for one design, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf)
- **Limited by** inputs: optimisation drives the design to the edge of every assumption, so an error of one assumption always lowers the output
- **Disagreement:** a margin of 0.11 in the confinement factor costs 150 MW of 500 MW net electric power
- **Next:** publish each design point with the probability to reach its target instead of one number

## thermal stability of the burn: control of the fusion power

- **Used because:** the exponent of the losses in the stored energy exceeds that of the alpha power above 7 keV with IPB98(y,2) and 10 keV with ISS04, if these hold with alpha heating, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf)
- **Limited by** theory: transport response to alpha heating
- **Next:** temperature perturbations in SPARC or ITER at a gain above 5

## thermonuclear reactivity: ions that are not Maxwellian

- **Used because:** collisions keep the bulk close to a Maxwellian in reactors. In present devices beams and waves create up to half and more of the reactions, [Maslov 2023](https://doi.org/10.1088/1741-4326/ace2d8)
- **Limited by** inputs: tails of the ion distribution
- **Disagreement:** the largest fusion power of JET came from beam ions on thermal ions
- **Next:** neutron spectra that separate both contributions in every record discharge

## classical slowing down: fast ions with Alfven modes and turbulence

- **Used because:** drag and scattering of single fast ions agree with measurements in quiet plasmas, [Lazerson 2021](https://doi.org/10.1088/1741-4326/ac0771)
- **Limited by** experiment: loss and redistribution depend on many small modes
- **Disagreement:** stiff transport above a threshold in DIII-D, up to factor 2 between calculated and measured particle source of beams in W7-X
- **Next:** critical gradient of fast ions measured at reactor values of speed over Alfven speed

## linear stability of Alfven eigenmodes: threshold of alpha driven modes

- **Used because:** frequency and structure are reliable, so the modes that can exist are known even if the threshold is not, [Fujita 2021](https://doi.org/10.1088/1741-4326/ac0e72), [Schatzlmayr 2025](https://doi.org/10.1088/1361-6587/add0df), [Eder 2020](https://doi.org/10.1063/5.0022117), [Collins 2016](https://doi.org/10.1103/physrevlett.116.095001)
- **Limited by** theory: small difference of drive and damping, sensitive to the q profile
- **Disagreement:** threshold in TFTR differs by a factor of 15 in alpha beta between discharges with different q profile
- **Next:** range of alpha transport between no modes and the critical gradient instead of one growth rate

## radiation in ionisation equilibrium: impurities that move faster than they ionise

- **Used because:** in the hot core transport is slow against ionisation. Zero-dimensional limits of the impurity content agree with a transport code within a factor of 1.5, [Puetterich 2019](https://doi.org/10.1088/1741-4326/ab0384)
- **Limited by** inputs: impurity content is not predicted
- **Disagreement:** calculated cooling factors of tungsten differ by up to a factor of 2 with the set of configurations
- **Next:** bolometry with measured impurity density at 10 to 20 keV

## coils as filaments or simple winding packs: peak field, forces and distance of stellarator coils

- **Used because:** the vacuum field on the axis is exact to 1e-5, only the field at the conductor depends on the finite size, [Gil 2025](https://doi.org/10.48550/arxiv.2507.12681)
- **Limited by** numerics: the winding pack size sets the peak field
- **Disagreement:** stress in the support structure is missing in the stellarator version of PROCESS
- **Next:** coil sets with finite size, load deformation and tolerances in the optimisation

## Adjusted inputs

Inputs that calculations set away from their physical value.

| Model | Input | Used over physical value | Reason | Effect on the result | What remains valid |
|---|---|---|---|---|---|
| MHD | parallel resistivity | \(100\) to \(100\) | numerics: JOREK of edge modes in ITER, layers of the real width are below the grid and about one ion gyroradius, [Becoulet 2022](https://doi.org/10.1088/1741-4326/ac47af) | strong | reconnection, stochastic edge and threshold do not transfer. Coil current 45 to 60 kAt for suppression is a trend, not a prediction |
| MHD | parallel resistivity | \(40\) to \(40\) | numerics: JOREK of suppression in KSTAR, also half of the diamagnetic term, [Kim 2020](https://doi.org/10.1088/1741-4326/ab5cf0) | strong | penetration is easier and ballooning modes are less stabilised, agreement with the experiment counts as fitted |
| MHD | parallel resistivity | \(10\) to \(10\) | numerics: JOREK of external fields in ASDEX Upgrade, [Orain 2019](https://doi.org/10.1063/1.5091843), [Orain 2016](https://doi.org/10.1088/0029-5515/57/2/022013) | strong | islands and chaotic layer too large. The bifurcation at weak electron flow remains with smaller islands |
| MHD | parallel resistivity | \(10\) to \(10\) | numerics: benchmark of three codes for a vertical event, the wall resistivity and the diffusivities are raised by the same factor, [Artola 2021](https://doi.org/10.1063/5.0037115) | strong | a common factor keeps the order of the times, the event runs ten times faster. Ratios to the Alfven time do not transfer |
| MHD | parallel resistivity | \(1000\) to \(1.00\cdot10^{6}\) | numerics: ITER disruption with S = 1e5 on axis and 1e2 at the wall, factor follows from S of the experiment, [Strauss 2010](https://doi.org/10.1063/1.3474922) | strong | quench times and rotation of the force are not predictions. Forces are given against growth times wall time instead |
| MHD | parallel resistivity | \(1\) to \(10\) | numerics: in the current quench the decay time is inversely proportional to the resistivity. Physical values are possible in the cold plasma, the core is cut off at a fixed temperature, [Hoelzl 2021](https://doi.org/10.1088/1741-4326/abf99f), [Artola 2021b](https://doi.org/10.48550/arXiv.2112.05600) | strong | a cut-off in the hot core changes little, a raised value in the cold plasma shortens the quench in proportion |
| MHD | parallel resistivity | - | numerics: disruption by a wall mode, the drive is ideal, [Wan 2026](https://doi.org/10.48550/arXiv.2606.02349) | weak | the sign is reversed: higher resistivity delays the onset. Order of the thermal quench is kept |
| MHD | parallel resistivity | \(1\) to \(6\) | numerics: constant value above 2.1 keV for low modes after material injection, [Kong 2024](https://doi.org/10.1088/1741-4326/ad96ca) | weak | low modes and drift of the material unaffected according to the authors, no scan |
| MHD | parallel resistivity | - | missing_physics: diffusion of current by small-scale turbulence, electron viscosity or stochastic field, also used to keep sheets on the grid, [Liu 2025](https://doi.org/10.1088/1361-6587/ae0f51), [Hoelzl 2021](https://doi.org/10.1088/1741-4326/abf99f) | strong | size of the edge mode depends on the value chosen. With the value of stochastic field theory the current spike of a disruption is reproduced |
| MHD | effective perpendicular kinematic viscosity | \(1\) to \(10\) | numerics: perpendicular viscosity 2 m^2/s in one run and 0.2 m^2/s in the next, ASDEX Upgrade, [Orain 2019](https://doi.org/10.1063/1.5091843) | strong | at the high value viscosity exceeds the neoclassical friction and edge modes are too stable. The border between mitigation and suppression moves |
| MHD | effective perpendicular kinematic viscosity | - | missing_physics: turbulent viscosity as a stand-in for momentum transport of turbulence, [Hu 2020](https://doi.org/10.1088/1741-4326/ab8b79) | strong | threshold for penetration with the exponent 7/12 in the viscosity |
| MHD | parallel over perpendicular heat diffusivity | \(0.1\) to \(1\) | numerics: parallel heat conduction reduced to keep the time step and the grid, [Artola 2021](https://doi.org/10.1063/5.0037115), [Wan 2026](https://doi.org/10.48550/arXiv.2606.02349) | strong | thermal quench longer, exponent about -1/2 instead of -1 because pressure changes the field topology |
| MHD | resistive time of the wall | \(0.1\) to \(1\) | numerics: wall time shortened to bridge the distance to the Alfven time, [Krebs 2020](https://doi.org/10.1063/1.5127664) | strong | growth inversely proportional to the wall time. Valid if wall, plasma and halo times keep their order |
| LIN | ion sound speed | \(0\) to \(1\) | convention: index 5/3 in linear codes, some set it to 0 or remove the parallel motion, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | weak | marginal points of ergodic systems unchanged, growth rates and sound continua are not |
| LIN | ion thermal speed sqrt(2 T/m) | \(0.5\) to \(0.5\) | fit: parallel viscosity as a model of Landau damping of the wall mode, coefficient 0.5 fits DIII-D, [Chu 2010](https://doi.org/10.1088/0741-3335/52/12/123001) | strong | the rotation threshold is fitted. The same model fails at low torque, where drift resonances matter |
| MHD | mean ion mass | - | numerics: heavier ions lengthen the Alfven time in explicit or strongly separated runs, common knowledge | weak | slow motion through force balance is unchanged, ideal growth falls with the root of the mass, tearing with its fifth |
| MHD | effective heat diffusivity | - | fit: perpendicular diffusivities and sources fixed so that the profiles before the event match the experiment, [Cathey 2020](https://doi.org/10.1088/1741-4326/abbc87) | strong | fast phases unaffected. Recovery, period of edge modes and sawteeth follow the chosen values |
| LIN | parallel resistivity | \(0.2\) to \(1.9\) | fit: Lundquist number of the plasma response scanned from 0.53e8 to 5.3e8 around the physical 1e8, the value 0.8e8 lies closest to the measured torque, [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007) | strong | agreement of the torque is no test of the torque theory. The trend with collisionality remains |
| BA | field in the plasma over vacuum field | \(1\) to \(1\) | missing_physics: amplification set to 1, the plasma response is left out, [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007) against | strong | torque wrong by up to a factor 10 in either direction, dependence on the coil current remains |
| BA | poloidal speed of the main ions | \(2\) to \(2\) | fit: constant of the poloidal flow fitted to 1.4, a neoclassical code gives 0.7, [Cole 2011](https://doi.org/10.1103/PhysRevLett.106.225002) | strong | position of the torque peak is fitted, its existence is not |
| TR | diffusivity of the toroidal momentum | - | fit: diffusivity and pinch fitted to the relaxation of the rotation, then used to extract the torque, [Sun 2010](https://doi.org/10.1088/0741-3335/52/10/105007) | strong | the measured torque inherits the error of the transport model |
| NEO | magnetic drift of a thermal ion T/(e B R) | - | numerics: magnetic drift within the surface dropped to keep the equation local and conservative, [Matsuoka 2015](https://doi.org/10.1063/1.4923434) | strong | fluxes valid for large ExB drift, artificial peak at vanishing electric field in stellarators. Harmless in tokamaks |
| DK | radial electric field | - | convention: electric field set to zero in calculations of alpha particle and fast-ion losses, [Velasco 2021](https://doi.org/10.1088/1741-4326/ac2994) | unknown | ranking of the magnetic drifts valid, the losses of ions far below the birth energy are not |
| DK | birth energy of fast ions | \(0.0143\) to \(0.0143\) | convention: 50 keV ions in W7-X stand for alpha particles in a reactor at equal relative gyroradius, [Velasco 2021](https://doi.org/10.1088/1741-4326/ac2994) | weak | collisionless losses transfer, collisions and the electric field do not |
| BA | effective ion charge | \(0.59\) to \(0.59\) | convention: pure deuterium at a measured effective charge of 1.7, [Martitsch 2016](https://doi.org/10.1088/0741-3335/58/7/074007) | unknown | regimes shift in collisionality, the 1/nu torque is too large |
| GK | normalised temperature gradient R/L_T | \(0.85\) to \(1.15\) | fit: gradients moved within their errors until the heat flux matches the power balance, [Hoefler 2025](https://doi.org/10.1038/s41467-025-56997-2), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | strong | the flux is no test any more. Fluctuations, cross phases and other channels remain tests |
| GK | electron mass | \(1\) to \(9\) | numerics: heavier electrons, mass ratio 400 or more, make runs with ion and electron scales affordable, common knowledge, [Belli 2020](https://doi.org/10.1103/physrevlett.125.015001) | unknown | trends of the coupling remain, level of electron transport and isotope effect do not transfer |
| GK | electron mass | - | numerics: massless electrons respond at once, trapped electrons are lost, [Monreal 2016](https://doi.org/10.48550/arXiv.1505.03000), [Goodman 2024](https://doi.org/10.1103/PRXEnergy.3.023010) | strong | no particle flux, no trapped electron modes, ion heat flux too low, zonal flow of stellarators wrong. Comparisons of linear ion modes between configurations remain |
| GK | volume average of the plasma beta | \(0\) to \(1\) | numerics: electron current and magnetic fluctuations dropped, [Citrin 2017](https://doi.org/10.1088/1361-6587/aa8aeb) | strong | valid well below the ballooning threshold. Stabilisation by pressure and fast ions and microtearing are lost |
| GK | collision frequency over bounce frequency | - | numerics: collisions dropped or replaced by numerical dissipation, [Goodman 2024](https://doi.org/10.1103/PRXEnergy.3.023010), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | unknown | ion modes far above threshold remain. Trapped electron modes, zonal flow damping and particle pinch change |
| GK | gyroradius over minor radius | - | convention: flux tubes take the limit of vanishing gyroradius at constant gradients, [McMillan 2010](https://doi.org/10.1103/physrevlett.105.155001) | weak | good in the core of large devices, too high flux in small devices, barriers and pedestals |
| GF | effective heat diffusivity | \(0.5\) to \(2\) | fit: level of the fluctuations and prefactors fitted to nonlinear runs, [Staebler 2021](https://doi.org/10.1088/1741-4326/ac243a), [Citrin 2017](https://doi.org/10.1088/1361-6587/aa8aeb) | strong | valid inside the parameter range of the runs. The absolute level is no prediction |
| TR | effective heat diffusivity | \(0.2\) to \(5\) | fit: diffusivity chosen to reproduce the measured profile, or constant values near 1 m^2/s, common knowledge | strong | describes the discharge only. No prediction for other heating, size or field |
| TR | core over edge temperature | \(1\) to \(1\) | fit: temperature and density at 0.8 to 0.9 of the radius fixed to the measurement, [GENE-KNOSOS-Tango 2025](https://doi.org/10.48550/arXiv.2503.08943) | strong | the core gradient is tested, stored energy and confinement time only in part because stiff cores follow the edge |
| TR | electron density | \(1\) to \(1\) | fit: influx of neutrals controlled until the measured particle content is reached, [Angioni 2022](https://doi.org/10.1088/1741-4326/ac592b) | strong | heat transport is tested, density and fuelling are not |
| TR | effective ion charge | \(0.5\) to \(1.5\) | missing_physics: impurity content set by hand, stands for sources and transport of impurities, [Luda 2021](https://doi.org/10.1088/1741-4326/ac3293) | weak | temperatures hold in clean plasmas with metal walls, dilution and radiation in seeded plasmas do not |
| GF | shearing rate of the E x B flow | \(0\) to \(1\) | fit: multiplier of the shearing rate chosen per discharge, or shear switched off, [Angioni 2023](https://doi.org/10.1088/1741-4326/acc193) | strong | stands for wrong rotation and quench rule. Barriers and high rotation are no prediction |
| TR | particle diffusivity | \(0.2\) to \(5\) | convention: diffusivity as fixed fraction of the heat diffusivity, pinch chosen to fit the density, common knowledge | strong | density peaking, fuel mix and impurity content are inputs in effect |
| ZD | confinement time over IPB98(y,2) | \(1\) to \(1.6\) | missing_physics: confinement factor above 1 assumed for a reactor, stands for improved core transport, [Rodriguez-Fernandez 2022b](https://doi.org/10.1088/1741-4326/ac1654) | strong | fusion gain follows the assumption. Gain at H = 0.8 to 1 shows the risk |
| EMP | confinement time over ISS04 | \(0.4\) to \(1\) | fit: confinement times of each configuration multiplied by a factor before the fit, [Dinklage 2007](https://doi.org/10.13182/FST07-A1281) | strong | trends within a device remain, absolute level of a new configuration is unknown by the spread of the factors |
| EDGE | effective particle diffusivity in the scrape-off layer | - | fit: particle diffusivity of transport codes chosen per discharge or copied from other devices, with a prescribed barrier in the pedestal, [Kaveeva 2020](https://doi.org/10.1088/1741-4326/ab73c1) | strong | upstream agreement is no test. Parallel and atomic physics remain valid |
| EDGE | effective cross-field heat diffusivity in the scrape-off layer | - | fit: heat diffusivity chosen so that the width follows a wanted value. The exponent is that of the peak heat flux for diffusion against conduction, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | strong | the peak heat flux is an input in disguise |
| EDGE | decay length of the parallel heat flux at the outer midplane | \(0.57\) to \(3.4\) | missing_physics: ITER divertor modelling uses 3.4 mm, between 1 mm of the regression and 6 mm of turbulence codes. Stands for the unknown transport, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | strong | heat loads and impurity demand shift by the same uncertainty |
| EDGE | parallel heat flux upstream | - | missing_physics: limit of the ion heat conduction to a fraction of the free streaming flux in place of kinetic transport. Older SOLPS4.3 runs switched it off with a coefficient of 1e5 for convergence, [Kaveeva 2020](https://doi.org/10.1088/1741-4326/ab73c1) | strong | symmetry of the inner and outer heat load of ITER depends on the switch at neutral pressures below 5 Pa, no effect above |
| EDGE | parallel resistivity | - | numerics: artificial electric conductivity across the field for convergence with drifts, [Kaveeva 2020](https://doi.org/10.1088/1741-4326/ab73c1) | weak | electric field unchanged according to the authors, no number given |
| EDGE | parallel electron heat conductivity over T^(5/2) | \(0.05\) to \(0.56\) | numerics: GBS divides the conductivity by 20 at the midplane and 4.8 at the target, TOKAM3X by 1.8, for the time step. The exponent is that of the upstream temperature, [Oliveira 2022](https://doi.org/10.1088/1741-4326/ac4cde) | strong | gradients along the field and the target temperature do not transfer |
| EDGE | power crossing the separatrix | \(0.4\) to \(2.2\) | fit: sources set so that density and temperature at the separatrix match the measurement. The exponent is that of the target temperature. The factors show the spread of more than 5 between codes, not each code against the experiment, [Oliveira 2022](https://doi.org/10.1088/1741-4326/ac4cde) | strong | separatrix values are fitted, only profiles, fluctuations and target values are tests |
| EDGE | magnetic field on axis | \(0.67\) to \(0.67\) | numerics: the experiment itself was run at a field lower by 1.5 so that the codes resolve the drift scale, with low density to avoid neutrals, [Oliveira 2022](https://doi.org/10.1088/1741-4326/ac4cde) | unknown | a fair test at that point. Transfer to full field and to dense divertors is not tested |
| GK | electron mass | \(9\) to \(9\) | numerics: mass ratio 400 instead of 3600 in the first global gyrokinetic run of ASDEX Upgrade with a separatrix, [Michels 2022](https://doi.org/10.1063/5.0082413) | strong | profiles differ from the runs with the physical ratio, which were done as well |
| EDGE | concentration of the seeded impurity in the divertor | \(0.18\) to \(0.34\) | missing_physics: calculated impurity demand divided by 2.9 to 5.5 for losses to neutrals, spreading and broadening that the model lacks, [Body 2025](https://doi.org/10.48550/arXiv.2504.05486) | strong | parameter dependence usable near the calibration, absolute values not |
| MHD | electron density at the separatrix | - | convention: separatrix density set to a quarter of the pedestal density in EPED, measured ratios reach 0.3 to 0.6 with gas puff, [Luda 2021](https://doi.org/10.1088/1741-4326/ac3293) | strong | pedestal height too high in dense or gas fuelled plasmas |
| TR | pedestal width in normalised poloidal flux | - | fit: average temperature gradient over pedestal temperature fixed to 0.5 per cm as seen in several devices, in place of a transport model, [Luda 2020](https://doi.org/10.1088/1741-4326/ab6c77) | strong | predictions of ASDEX Upgrade remain good, extrapolation to other sizes rests on the constant |
| ZD | impurity density over electron density in the radiating edge | - | fit: edge impurity fraction of W7-X adjusted to 4 percent before and below 1 percent after boronisation. It absorbs the error of the radiation constant, [Fuchert 2020](https://doi.org/10.1088/1741-4326/ab6d40) | weak | scaling with power testable, absolute limit fitted |
| AN | ion energy at impact on the target | - | convention: ions reach the wall with the single energy 2T+3ZT and normal incidence in many erosion estimates, common knowledge | strong | yields near the threshold change by orders of magnitude, above 100 eV by less than a factor 2 |
| ZD | mean square over squared mean of the pressure | \(0.7\) to \(1.4\) | convention: peaking is prescribed, such as temperature 2.0 and density 1.5 for tokamaks, 3.0 and 1.0 for stellarators | strong | fusion power is proportional to the factor. Ratios between designs with equal shape remain valid |
| ZD | effective ion charge | \(0.6\) to \(1.4\) | convention: fixed value between 1.5 and 3.4 in performance studies, the impurity source is not calculated, [Wurzel 2022](https://doi.org/10.1063/5.0083990) | strong | dilution and radiation change with it, the triple product needed grows by a factor of 3 over this range with carbon, without radiation |
| ZD | confinement time over IPB98(y,2) | \(1\) to \(1.5\) | convention: factor of 1 or more on the confinement scaling is chosen to reach the target | strong | gain and net power hold only if the factor is reached. Fusion power of a burning plasma changes with its power 4 in the five models of EU-DEMO |
| ZD | energy confinement time | \(1\) to \(2\) | fit: factor per configuration in the ISS04 scaling is iterated within user limits, no method predicts it, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | strong | design point shows the confinement that is needed, not the one that is expected |
| ZD | share of the alpha power that stays in the plasma | \(0.8\) to \(1.05\) | convention: 0.8 for stellarators in PROCESS, 1 or 0.95 for tokamaks | weak | gain changes strongly only near ignition. Local heat load of lost alpha particles is not covered |
| ZD | radiated power inside the separatrix | \(0.3\) to \(1\) | fit: only a part of the calculated radiation is subtracted from the heating power to match transport codes with the confinement scaling | strong | the scaling was fitted without this subtraction, so radiation and confinement factor cannot be judged separately |
| RX | one minus the wall reflection of cyclotron waves | \(0.4\) to \(3\) | convention: reflection of 0.6 is assumed without measurement for a reactor wall, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | weak | synchrotron loss changes as the power 0.6 of the absorption, relevant above 20 keV and 8 T |
| ZD | resistance of the plasma ring | \(0.66\) to \(0.66\) | fit: factor 0.66 on the design guideline matches calculations with ASTRA for EU-DEMO | strong | flat top time is inversely proportional to it. It does not transfer to other profiles |
| ZD | flux lost in the resistance during current rise | \(0.4\) to \(1\) | convention: coefficient 0.2 for early heating against 0.4 measured in ohmic plasmas, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | weak | flat top time of a design with a small solenoid is optimistic |
| ZD | density times radius times driven current over power | \(0.7\) to \(1.5\) | convention: normalised efficiency 0.3 independent of temperature and radius, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | strong | holds near the axis at 25 keV central temperature. Off axis it falls by trapping |
| ZD | absorbed heating power over electric power | \(1\) to \(1.6\) | convention: 0.4 to 0.5 for gyrotrons and beams, present systems reach 0.2 to 0.4 including transmission, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | strong | recirculating power of steady-state tokamaks scales inversely. Weak for ignited stellarators |
| ZD | gross electric power over heat | \(0.95\) to \(1.3\) | convention: 0.316 for water, 0.41 for helium, more for advanced blankets that were never built, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | strong | net power is more sensitive than gross power by the factor 1/(1 - recirculating fraction) |
| COLL | slowing-down time on electrons | \(1\) to \(2\) | missing_physics: classical value is kept although Alfven modes and turbulence shorten the residence of fast ions | unknown | alpha pressure and heating profile are upper limits. Total alpha heating stays valid while losses are small |
| DK | linear drive of the mode by fast ions over its frequency | \(1\) to \(100\) | missing_physics: mode amplitude is prescribed or damping is raised to match the measured loss of fast ions | strong | position of the resonances remains valid, the size of the loss does not transfer |
| CIR | displacement or tilt of a coil | - | convention: optimised coils are exact filaments without deviation, load deformation or winding pack | strong | field quality below the level of 1e-4 is not reached by the real coils |
| CIR | peak stress in the coil structure | \(0\) to \(1\) | missing_physics: stress of the support structure is ignored, only the ground insulation is checked, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | unknown | field strength in stellarator design scans has no upper limit from the structure |
| RPT | electron temperature | \(0.5\) to \(2\) | convention: temperature at the edge of the calculation, such as 2 keV at 90 percent of the radius, is prescribed, [Hegna 2025](https://doi.org/10.1017/s0022377825000364) | strong | core of a stiff plasma follows this value, so the fusion power is an assumption in part |
| ZD | deuterium and tritium density over electron density | \(0.95\) to \(1.1\) | convention: helium content of 5 percent or 5 confinement times of residence is assumed | strong | fusion power changes with the square. Ignition disappears beyond about 15 confinement times |
