# Prediction of plasmas from models and evidence: roadmap

MILCA collects the models of a plasma from first principles to regressions over all experiments. A prediction combines them
and states its error. This plan covers the empirical end and the combination. The mechanisms themselves
are in the [MHD roadmap](mhd-roadmap.md) with [islands and transport](mhd-roadmap.md#i-islands-and-transport).

## Difference to integrated transport modelling

Integrated modelling solves one chain of transport models for one discharge.

| Question | Integrated modelling | Here |
|---|---|---|
| model chain | chosen by the user | [chosen by error and cost](model-budget.md) for the quantity of interest |
| coefficients | calibrated per device or regime | common law, with the measured scatter between devices as error |
| error of a new device | from the inputs | tested on devices left out, compared with the predicted one |
| experiments | validate the result | enter the model next to the simulations |
| next step | | measurement, theory or code with the largest gain |

Integrated modelling is one of the chains and the benchmark: it predicts the energy of ASDEX Upgrade discharges with a
mean error of [5.8 %, scaling laws with 22 %](https://doi.org/10.1088/1741-4326/ac3293). A regression over profiles is
useful only where it comes close at a fraction of the cost, or where the transport model has no calibration.

## Steps

| Step | Content | Gate |
|---|---|---|
| EP1 (done) | [error budget](model-budget.md) of model chains, choice of models by cost and accuracy | hand-calculated cases |
| EP2 (done) | [scaling laws](scaling-laws.md) with scatter between devices and similarity constraint | error on a left-out tokamak equals the predicted one within 10 % in the rms |
| EPQ (done) | [quantities, relations, evidence](../doc/user/quantities/index.md) of all topics and chains of them with loops, measurements and errors | published operating points of ITER and Stellaris inside the bands |
| EP3 (done as far as open data allow) | the same for [stellarators](scaling-laws.md#stellarators), points read from published figures | printed means of W7-X and ASDEX Upgrade reproduced within 0.02, error on devices outside of the fit: a factor of 1.6. New exponents need the inputs of each discharge, which are not public |
| EP4 (done) | [0-D balance](model-ladder-plan.md#0-d-balance) with fusion power, radiation and scaling laws, exact derivatives for the budget | published ITER reference point (400 to 500 MW and 3.7 s) inside the 68 % band of the [chain](../doc/user/quantities/index.md) `iter-burn`, median 358 MW (52 to 1460) and 3.9 s (1.9 to 6.9), gain of a loop against its exact value |
| EP5 (tested, not adopted) | generalised law: Gaussian process about the power law. Far from the data it returns to the power law | failed: error on left-out devices 0.24 to 0.27 against 0.23 of the power law, on left-out blocks of discharges of known devices 0.135 against 0.143 |
| EP6 | profiles \(T(r),n(r)\) instead of scalars: exact power and particle balance, neoclassical flux computed (I3, I4), only the remaining flux learned in dimensionless variables | one time slice against measured points: reduced \(\chi^2\), rms and cost next to integrated modelling and polynomial fits. Then devices left out |
| EP7 | simulations as second source: gyrokinetic or quasilinear flux as prior mean, measurements correct it | gain over EP6 on left-out devices, bias of the simulation recovered on a synthetic case |
| EP8 | rotation, bootstrap current and island widths with the range of [resonant shielding](resonance-range.md) | published discharges inside the range, or the reason |
| EP9 (done) | [design of experiments](next-measurement.md): discharge or measurement with the largest gain for a target | choice confirmed on 15 of 16 published tokamaks |
| EP10 (done) | [cost of progress](cost-model.md): money and work spent per part of plasma physics, marginal cost of a better model, a faster code or better evidence, change by AI | ranking of steps by narrower band per euro that survives the errors of its inputs |
| EP11 (in the program) | Bayesian [scaling laws](scaling-laws.md#posterior-distribution): levels and slopes of class, device, configuration and discharge with partial pooling, priors on their variances, Student errors, errors in all inputs with the noise of \(P\) shared by \(\tau_E=W/P\) and \(P\), averages over competing laws | parameters of synthetic data recovered, 68 and 95 % intervals cover as often as stated, agreement with an open-source sampler |
| EP12 (priors, dimensionless variables and calculated mean in the program, two terms not identifiable without measured edge energy, no calculated configuration factor passes, also not with gyrokinetic modes) | physics in the law: [priors on exponents](scaling-laws.md#dimensionless-variables) from similarity, gyro-Bohm limit and scans in one device, fits in dimensionless or engineering variables with the exact Jacobian between them, [core and edge barrier](scaling-laws.md#edge-barrier-and-core) as two terms, EP7 with a [calculated mean](scaling-laws.md#calculated-mean-with-a-discrepancy) and a hierarchical discrepancy in \(\rho_*,\beta,\nu_*\) and geometry | each extension beats EP11 on devices left out, or is reported as no gain like EP5 |
| EP13 (done) | catalogue of published laws: L-, H-, I-mode, Ohmic, negative triangularity, spherical tokamaks, stellarators with and without configuration factor | each law reproduces a printed value of its source ([table](confinement-laws.md#each-law-against-its-source)), and states its data and its definition of power, density and energy |
| EP14 (in the program and [in the browser](../doc/apps/index.md), open: with nine inputs and 16 tokamaks the trend warning finds a difference of 1.2 in an exponent in one case of ten) | diagnosis of every fit and prediction: trends [inside and between devices](scaling-laws.md#trends-inside-and-between-devices), [distance from the data](scaling-laws.md#distance-from-the-data) in both sets of variables with the variable that extrapolates, [coverage](scaling-laws.md#coverage-on-left-out-devices) on devices left out | each warning appears on a case made for it and stays silent on a good one, in the program and in the browser |
| EP15 (in the program) | [joint posterior](joint-posterior.md) of tokamaks and stellarators: the profile equations of every plasma with uncertain transport, edge and devices inside, energies and temperatures as data, transfer between the classes inferred | synthetic worlds recovered as often as stated, hidden temperatures predicted, devices left out predicted at least as well as by the fitted law |

EP11 comes first, EP13 beside it, EP12 and EP14 follow. Laws are compared by their prediction for devices left out. Bayes factors are given beside it with their change under other priors, since they depend on them.

Flexible models without a law behind them fail outside their data. In a [public study](https://doi.org/10.5281/zenodo.23145187)
of the tokamak set a random forest beats the power law by 29 % on known devices and has twice its error on unknown ones. The
similarity constraint gave the smallest error for devices larger than all others. EP6 and EP7 therefore keep the constraint and
the balances exact. A smooth correction common
to all devices (EP5) does not transfer to a new one. The scatter between devices therefore points to quantities the
database does not hold, such as profiles, rotation and impurities, or to differences between the measurements.

## Reduced models for reactors

New models are taken in the order of their effect on a reactor design against the work and the computing time they cost. The order is a
judgement from the [quantity tables](../doc/user/quantities/index.md) and the [cost model](cost-model.md). Each model meets the
[contract of a rung](model-ladder-plan.md#contract-of-a-rung): derivation, analytical limits, generated kernels, exact derivatives, separate
errors, one benchmark inside of MILCA and one outside.

| Step | Model | Decides | Computing |
|---|---|---|---|
| R1 (done) | [radiating divertor and detachment on one field line](divertor-detachment.md) | heat load and erosion of the target | ms |
| R2 (done) | [current quench with runaway electrons](disruption-runaways.md) | damage by a disruption, tokamak | ms |
| R3 (done) | [pellet ablation and deposition](pellet-fuelling.md) | density in the core | ms |
| R4 (done) | [electron cyclotron rays, absorption, current drive](electron-cyclotron-waves.md) | heating of stellarators, control of islands | s |
| R5 (done) | [steady profiles with critical gradient and neoclassical flux](profile-transport.md) (I4, EP6) | fusion power | s |
| R6 (done) | pressure limit of the edge barrier from ballooning and peeling modes | fusion power of a tokamak | min |
| R7 (done) | [vertical instability with conducting walls](vertical-stability.md) | elongation, disruptions | s |
| R8 (done) | [neutral beam deposition and slowing down](neutral-beams.md) | heating, current drive, fast-ion pressure | s |
| R9 (done) | [neutron load of the wall in 3D](neutron-load.md) | lifetime of the blanket | s |

R6: [height of the edge barrier](edge-barrier.md), 89 kPa for ITER against 92 kPa of EPED, a factor of 1.4 (rms) against four measured heights at conventional aspect ratio, not valid for spherical tokamaks.

## Fusion power of tokamaks and stellarators

The uncertain parts of a predicted fusion power are the turbulence, the edge and the impurities. Each step holds for tokamaks,
quasi-symmetric and other stellarators, or states why not. Each names its evidence before the work starts.

| Step | Model | Computing | Verification | Validation against measurements |
|---|---|---|---|---|
| F1 (done) | edge barrier (R6) as edge value of the [profiles](profile-transport.md) of ITER and of the [operating map](operating-map.md) | min | EPED heights | published heights of five tokamaks |
| F2 (done) | threshold and stiffness of ion turbulence in ITER and present tokamaks from F4 instead of a formula. Within 3 % of global gyrokinetics in ITER. Against seven measured discharges better than the closed laws for the ions, worse for the electrons, whose error TGLF shares at the same gradients ([cause](profile-transport.md#measurements)). Rotation and magnetic fluctuations are contained. Open: fast ions | min | published gyrokinetic profiles of ITER | profile database, JET stiffness |
| F3 (done) | [operating map](operating-map.md): density and heating within the limits of density, pressure, H-mode and wall, size against gain | s | 0-D balance, operating points of the ITER design within 3 % | two JET discharges with tritium |
| F4 (done) | [linear gyrokinetics on field lines](gyrokinetics.md) with kinetic electrons, collisions and trace impurities, quasilinear fluxes | 0.1 s per mode | GX, stella, GENE, analytic slab and trapped-electron limits | density peaking, W7-X profiles |
| F5 (program done) | density profile from neoclassical and turbulent particle flux with sources. Open: comparison with measured peaking | s | drift kinetics, source-free limit | peaking against collisionality, W7-X with and without pellets |
| F6 (done for tokamaks) | tungsten and other impurities in the core: [neoclassical flux, density and radiation of tungsten](impurity-transport.md) with the ambipolar electric field, turbulent flux from the modes of F4 and settled profiles of ITER and Stellaris with tungsten (done). Open: a rotating plasma, measured tungsten peaking | s | analytic limits, SFINCS, NEO-2 | impurity confinement of W7-X and W7-AS, tungsten peaking of tokamaks |
| F7 (done) | [best next measurement](next-measurement.md): narrowing of any prediction by any measurement, cost | s | linear Gaussian case, events in closed form | choice of the next device on published discharges of 16 tokamaks |
| F8 (done) | runaway electrons: [kinetic seed and avalanche](runaway-kinetics.md), [current quench](disruption-runaways.md) on any nested surface, losses in stochastic fields and by drift orbits, effect on the current quench | s | limits of Connor and Hastie, Rosenbluth and Putvinski, conductivity of Braams and Karney, conservation of particles, DREAM | onset fields of TEXTOR, FTU, DIII-D, runaway currents and quench times of ASDEX Upgrade and JET, runaway electrons in coil ramps of ATF, HSX, TJ-II |
| F9 (heat, density, parallel flow, potential, drifts, charge states, atoms with radiation and program done, open: atoms with drifts and in stellarators, convergence with 4 % radiator) | [fluid transport in 3D](transport-3d.md) from the axis to the wall with islands, stochastic regions, open lines and all divertors, tokamak and stellarator | s in 2D, min in 3D | manufactured solution, two-point model, line model attached and detached, Monte Carlo atoms, finite elements, critical island width | published heat loads of an island divertor, measured targets of TCV: with 99 % recycling load, width and electron temperature within 27 %, density 7 to 8 times too high |
| F10 (loads, tungsten, atoms done) | [loads of wall and divertor in 3D](wall-loads.md) by thermal ions and electrons, fast ions, neutrons and radiation on one mesh, tungsten released by them and its penetration to the plasma edge as source of F6 | min | free flight, closed walls, orbits from constants of motion, alpha loss of ARIES-CS within 10 % of SIMPLE, radial diffusion against drift kinetics | tungsten erosion of tokamaks, heat loads of W7-X, published loads of ITER and ARIES-CS |
| F11 (electrons along open lines done, [ions](edge-ion-kinetics.md) in a given background) | [drift kinetics](edge-line-kinetics.md) on the mesh of F9 where the mean free path is long: heat flux along open lines, sheath | s per line | fluid limit of F9, collisionless limit, Monte Carlo | target profiles of hot scrape-off layers |

Transport up to the wall uses four approaches on one mesh, with the same wall, rates, sources and coefficients:

| | Continuum | Monte Carlo |
|---|---|---|
| Fluid | F9: profiles, wall loads | check of F9 on simple cases |
| Kinetic | F11: long mean free path | F10: neutrals, impurities, alphas |

In a tokamak and in a quasi-symmetric stellarator the neoclassical particle flux is ambipolar for any radial electric field at lowest order, and temperature
gradients can screen impurities. In other stellarators the electric field follows from the fluxes. In the ion root it points inwards and pulls impurities in by
\(Z e E_r/T\). F6 has to give both limits from one equation.

Runaway electrons need a toroidal loop voltage and enough flux for the avalanche. In a tokamak and a quasi-axisymmetric stellarator with net current the
flux is that of the current. In every stellarator it is that of the coils while their current changes. At constant coil currents and without net current
there is none. F8 uses one kinetic equation for all of them, in which the field enters through averages over the surface.

F10 needs no symmetry and no nested surfaces outside the plasma: the wall is a set of triangles and the field is given in space, so that
X-points, island divertors, divertors of quasi-axisymmetric stellarators without islands and limiters are inputs of the same model.

## Next steps and open fixes

In this order. A fix comes before a new model that uses it.

| | Fix | Evidence | Done when |
|---|---|---|---|
| X1 | loss of alpha particles differs between orbits in space, Boozer angles and SIMPLE | [ARIES-CS](wall-loads.md#checks): 6.2 ± 0.2, 5.6 ± 0.3 and 5.2 ± 0.2 % in one equilibrium, 5.4 ± 0.1 against 4.9 ± 0.2 % in another, not due to steps, field grid or radial current | the same births give the same losses particle by particle. In Boozer angles MILCA, SIMPLE, FIRM3D, ESSOS and ASCOT5 [agree up to 10 ms](wall-loads.md#checks) but for chaotic orbits and the field of booz_xform. At 1 s SIMPLE and MILCA lose the same number within 0.9 % of the births in 16 equilibria, except for SIMPLE in flux coordinates in one whose radial current makes Boozer angles inexact. ASCOT5 in HSX loses 2 % more than either, cause open. Suspects: grid of the field for orbits in space, births and wall |
| X2 | particles that leave the confined region go on in space to the wall with coils and divertor | [`alpha_orbits`](fast-ions.md#to-the-wall) does so for beams and alpha particles in tokamaks with a wall. Stellarator with coils not yet run | loads of a stellarator wall by alpha particles in minutes |
| X3 | evaluation of splines point by point allocates memory and opens a parallel region in FortNum | an eighth of the time of `alpha_orbits`, more for orbits in space | none of both for a single point |
| X4 | Coulomb logarithm fixed at 15 in the fluid background and in the impurities along a field line | [F9](transport-3d.md), [F10](wall-loads.md) | (10) of the wall loads everywhere |
| X5 | density in front of the outer plate of TCV 7 to 8 times too high with fluid atoms and 1 % loss of ions | [F9](transport-3d.md#measured-target-load-of-tcv). Kinetic atoms with drifts give the density of the leg within 1.7 and of the midplane within 1.4 measurement errors | molecules in front of the plates, then the density at the plate within its error |
| X6 | turbulent fluxes of stellarators off by a factor of 1.9 on configurations left out of the fit, before 3.0 | [flux rule](gyrokinetics.md#stellarator-flux-rule) | within the band of nonlinear results, also with kinetic electrons |
| X7 | bootstrap current 9 % low at \(\nu_{*e}=2\), 1 % in the core of a reactor, electron cyclotron absorption 10 % off at 20 keV, where the plasma absorbs the whole wave | [verification chain](verification-chain.md) | needed only for a collisional edge or a thin hot plasma, then from drift kinetics and the hot tensor |
| X8 | the turbulent fluxes have no error of their wave numbers and velocities | [the programs of the drift-kinetic equation](bootstrap-current.md#numerical-errors), [its orbits](ambipolar-electric-field.md#radially-global-fluxes) and [`ion_cyclotron`](../doc/user/mhd/ion-cyclotron-heating.md) print one, and the [effective ripple](../benchmarks/effective-ripple) warns where its line is too short | each program prints a numerical error that covers the distance to a finer calculation |
| X9 | written by hand, their derivatives too: steps along the orbits in the local gyrokinetic solver. Derivatives by differences: shares of both modes where electron cyclotron waves enter the plasma again after the wall | [gyrokinetics](gyrokinetics.md), [electron cyclotron waves](electron-cyclotron-waves.md) | generated with FortSym, same results |
| X10 | slopes of the turbulent fluxes in the profile solver from finite steps. No derivatives of the driven current and of the heating by Bernstein waves | the linear modes, the absorption of electron cyclotron waves and the [tail of ion cyclotron heating](ion-cyclotron-tail.md#derivatives) have exact derivatives | flux rule with derivatives, same profiles. Driven current by the adjoint that gives its response |
| X11 | line radiation from fits to the temperature, where MILCA has rates of the charge states | [F6](impurity-transport.md) | one source of the rates in 0-D, in the profiles and in the edge |

| | Next model | Step | Evidence |
|---|---|---|---|
| N1 | fast ions in the turbulence ([D7](design-roadmap.md#d-complete-discharges)) | F2 | JET stiffness |
| N2 | [equilibrium with the current and pressure of the transport](steady-plasma.md), done inside the plasma edge. Open: with the edge of F9, comparison | F1, F9 | stationary profiles of a stellarator |
| N3 | atoms with drifts and in stellarators | F9 | target loads of W7-X |
| N4 | rotating plasma, measured tungsten peaking | F6 | peaking in tokamaks |
| N5 | losses of alpha particles with field ripple and Alfvén eigenmodes | F10 | published ITER cases |

## Repositories

| Repository | Content |
|---|---|
| MILCA | every model with its coefficients, derivatives and errors: first principles, reduced, empirical. Fits of coefficients common to many devices |
| [TIAGO](https://github.com/itpplasma/tiago) | state of one concrete discharge from its signals: sensor models, calibration, posterior |
| [plasma-prediction](https://github.com/itpplasma/plasma-prediction) | open data over all experiments, inputs, runs and results of EP2 to EP9 |
| [plasma-islands](https://github.com/itpplasma/plasma-islands) | published cases, inputs, runs and results of [I1 to I7](mhd-roadmap.md#i-islands-and-transport) |

The two project repositories hold no solver and stay private until their first publication. A step reads data there and
changes models here.
