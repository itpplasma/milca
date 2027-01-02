# Design specifications

One specification per model or method: equations, sources, checks and
status. User documentation: <https://itpplasma.github.io/milca/>.

## Project-level documents

- [Scope and design principles](scope.md)
- [Graph of plasma models](https://itpplasma.github.io/milca/page/user/model-graph.html): every model and its reductions
- [Verification chain](verification-chain.md): models that check each other where their ranges overlap
- [Confidence in the physics models](model-confidence.md): evidence, accuracy, freedom to tune, sensitivity and cost of every model, codes with licences
- [Models that check each other](verification-chain.md): pairs of models with a common range, limits of a chain of checks, gaps, recipe for a new pair
- [Evidence for the models of a predicted discharge](../doc/user/quantities/confidence.md): limits, models, codes and measurements for each model from launched power to loads, gaps first
- [Design roadmap](design-roadmap.md): criteria for stellarators and tokamaks, fast and reference models, order of work
- [Prediction roadmap](prediction-roadmap.md): empirical models, combination with simulation, repositories
- [Quantities, models, codes and evidence](../doc/user/quantities/index.md): what depends on what, with errors, sources and chains
- [Error budget of model chains](model-budget.md): weakest links, choice of models by cost
- [Cost of models, codes and evidence](cost-model.md): price of a better model or of a test, speedup of 67 codes
- [Plasma bundle: one plasma in one directory](plasma-bundle.md): schema, units, sign conventions, exchange with IMAS
- [Account of power, particles and reactions](power-ledger.md): balances, loss powers, confinement times, gains and densities with their definitions
- [Operating map](operating-map.md): fusion power and gain within all limits, start, probability of a gain
- [Fuel mixtures](fuel-mixture.md): D-T, D-D and D-He3 power, neutrons and ash of any mixture of H, D, T and He-3
- [Fusion of beam ions](beam-fusion.md): beam-target reactions along the slowing down, fed back into the profiles
- [Best next measurement](next-measurement.md): narrowing of a prediction by a measurement, cost, test on 16 tokamaks
- [Scaling laws over many devices](scaling-laws.md): exponents, similarity constraint, error for a new device
- [Model ladder plan](model-ladder-plan.md): implementation and checks of every rung, from speculative unified theories to trivial models
- [DESIGN.md](../DESIGN.md): canonical architecture
- [ROADMAP.md](../ROADMAP.md): plan and priorities
- [Tooling and development workflow](tooling.md)
- [Lessons](lessons/) per physics area

## Kinetic laboratory (1D–1V)

- [First 1X1V laboratory](first-example.md)
- [Steady Poisson and Fokker–Planck laboratory](steady-laboratory.md)
- [General damped transport](general-transport.md) and its
  [certificate argument](transport-certificate.md)
- [Particles and Eulerian free streaming](streaming-comparison.md),
  [particles, distribution and moments](streaming-moments.md)
- [Finite spherical source and Debye equilibrium](debye-sphere.md),
  [planar shielding relaxation](shielding-dynamics.md),
  [cold electron slab](slab-oscillation.md),
  [electromagnetic wave at a plasma edge](em-slab-reflection.md)
- [Student laboratory](student-laboratory.md),
  [animation and figure gallery](chapter-gallery.md)

## Axisymmetric equilibrium

- [Fixed-boundary Grad–Shafranov](grad-shafranov.md)
- [Prescribed-q inverse equilibrium](gs-inverse.md)
- [Free-boundary Grad–Shafranov](gs-free-boundary.md)
- [Native P2/P3 coarea evaluation](gs-coarea.md)

## Three-dimensional equilibrium

- [Common equilibrium core](equilibrium-core.md) and
  [verification harness](equilibrium-harness.md)
- Free boundary: [formulation and proof obligations](free-boundary-theory.md),
  [solver](spline-fourier-map.md#free-boundary),
  [convergence bounds near a rational edge transform](resonant-boundary-certificate.md)
- [Exact nested 3D references (Landreman, Issan et al.)](nested-oracles.md)
- [Input of `nested_equilibrium`](nested-equilibrium-input.md),
  [spline-Fourier inverse map](spline-fourier-map.md),
  [bootstrap current](bootstrap-current.md),
  [steady plasma](steady-plasma.md)
- [Direct flux map](flux-map.md)
- [Eulerian vector potential and labels](eulerian-3d.md)
- [Current sheets at rational surfaces (weak ideal, class b)](current-sheet-equilibrium.md)

## Non-nested equilibrium and islands

- [Equilibria with islands](island-equilibrium.md),
  [island driven by an external field in a cylinder](island-driven-cylinder.md),
  [range between shielded and open resonances](resonance-range.md)
- [NN1: vacuum and Solov'ev on the FEEC complex](equilibrium-nonnested.md),
  [mapped 3D domains](nn1-mapped-3d.md),
  [quasi-axisymmetric vacuum benchmark](nn1-qa-benchmark.md)
- [NN2: resistive relaxed lane](equilibrium-nonnested-nn2.md),
  [frozen fitted profiles](nonnested-profiles.md),
  [reduced MHD as its reduction](reduced-mhd-nn2.md)
- [Taylor (Beltrami) closure](equilibrium-beltrami.md),
  [metriplectic relaxation](metriplectic-relaxation.md)
- [Multi-region relaxed equilibrium (MRxMHD)](equilibrium-mrxmhd.md)
- [Relaxation comparators and adopted algorithms](relaxation-comparators.md),
  [energy-criterion island seeding](island-seed.md),
  [projected force, harmonic deflation and residual floor](nonnested-force.md)
- [G6 sample readback](g6-readback.md),
  [external sampled force diagnostic](g6-sampled-force.md)

## Stability, waves and response

Overview with programs, comparisons and open problems:
[magnetohydrodynamics](https://itpplasma.github.io/milca/page/user/mhd/index.html).

- [State and roadmap](mhd-roadmap.md)
- [Stability, response and bifurcation](stability.md)
- [Ideal displacement energy](ideal-xi.md),
  [S0 physical-mass spectrum](s0-spectrum.md),
  [local ballooning beta](ballooning-beta.md)
- [Shear-Alfvén continua, global modes and fast-ion drive](alfven.md)
- [Linear per-n MHD response](mhd-linear-response.md),
  [unified response operator family](response-unified.md)
- [Strip jets and preconditioning](response-strip-jets.md),
  [response calibration and qualification](response-qualification.md)
- [Drift kinetics: neoclassical transport and NTV](drift-kinetics.md),
  [magnetic islands](island-kinetics.md)
- [Transport of impurities](impurity-transport.md)
- [Drift-wave turbulence: spectra and transport coefficients](drift-turbulence.md)
- [Fuel pellets: penetration, source of density and drift](pellet-fuelling.md)
- [Steady profiles of temperature and density](profile-transport.md)
  and their [evolution in time](profile-evolution.md)
- [Density limit from the profiles with radiation](density-limit.md)
- [Electron cyclotron waves: rays, absorption and power deposition](electron-cyclotron-waves.md)
- [Current driven by electron cyclotron waves](electron-cyclotron-current.md)
- [Conversion of cyclotron waves above the cut-off density](cyclotron-wave-conversion.md)
- [Start of a plasma with cyclotron waves](cyclotron-start-up.md)
- [Ion cyclotron waves](ion-cyclotron-waves.md)
- [Ions heated by ion cyclotron waves](ion-cyclotron-tail.md)
- [Fast wave near the gyrofrequencies of the ions over several passes](ion-cyclotron-passes.md)
- [Neutral beams: births, heating, current and torque](neutral-beams.md)
- [Fast ions: deposition, pressure, current and losses for the transport](fast-ions.md)
- [Loads of beams and lost fast ions on the wall](beam-loads.md)
- [Guiding centres on the CPU and on the GPU, with derivatives](markers.md)

## Nonlinear MHD, walls and vacuum response

- [Nonlinear visco-resistive MHD](nonlinear-resistive-mhd.md):
  [weak form](vrmhd-weak-form.md), [assembly](vrmhd-section.md),
  [cylinder](vrmhd-cylinder.md), [torus](vrmhd-torus.md),
  [island in a slab](vrmhd-island-benchmark.md),
  [linear cylinder and island references](linear-mhd-oracles.md)
- [Coils, walls and passive structures](wall-model.md)
- [Vacuum response for JOREK](jorek-vacuum-response.md)

## Microscopic classical and quantum references

- [Microscopic many-body reference](microscopic-many-body.md) and
  [hierarchy campaign](hierarchy-campaign.md)
- Classical: [two-body interaction laboratory](interaction-laboratory.md),
  [matched classical pair quench](classical-pair.md),
  [isolated Coulomb cloud](microscopic-cloud.md),
  [periodic OCP oscillation and shielding](ocp-microscopic.md),
  [OCP correlation hierarchy](correlation-hierarchy.md)
- Quantum: [validation plan](quantum-microscopic-validation.md),
  [periodic two-electron quench](quantum-reference-gallery.md),
  [two-body Coulomb encounter](coulomb-encounter.md),
  [wave-packet models](packet-models.md),
  [finite-basis evolution](quantum-evolution.md),
  [fermionic Fock reference](quantum-fock.md),
  [fermionic correlations](quantum-correlations.md),
  [quantum versus classical correlations](quantum-classical-correlations.md),
  [ideal fermion ensembles](fermion-ensemble.md),
  [ideal Fermi gas](fermi-gas.md),
  [jellium cell](jellium-cell.md),
  [mean-field models](mean-field-cell.md),
  [screening and Wigner to Vlasov](screening-wigner.md),
  [hybrid quantum encounters](hybrid-encounter.md)
- Proton–proton fusion: [two-body potential](pp-fusion.md),
  [pionless EFT](pp-fusion-eft.md)

## Numerics, derivatives and error control

- [Numerical foundation](numerics.md),
  [numerical-method catalogue](numerical-methods.md),
  [geometry and charts](geometry.md)
- [Differentiability](differentiability.md),
  [adjoints and structural certificates](adjoints-structure.md)
- [Certification](certification.md),
  [error control and performance](error-control-strategy.md),
  [performance engineering](performance.md)
- [Analytical benchmark atlas](benchmarks.md),
  [published values as references](published-data.md),
  [theory map](theory-map.md), [references](references.md)

## Long-range scope

- [Capability catalogue](capability-catalogue.md),
  [model family](model-family.md), [species models](species-models.md),
  [moment models](moment-models.md), [representations](representations.md),
  [collisions](collisions.md), [coupling of background and response](coupling.md)
- [Transport and multiscale coupling](transport-multiscale.md),
  [adaptive multiscale and uncertainty](adaptive-multiscale-uq.md),
  [time-dependent extension](transients.md)
- [Equilibria, imported candidates and inference](equilibria-inference.md),
  [foreign fixed-boundary inputs](equilibrium-import.md),
  [real-device applicability](devices.md),
  [current quench and runaway electrons](disruption-runaways.md),
  [kinetic equation of runaway electrons](runaway-kinetics.md),
  [neutron load of the first wall](neutron-load.md),
  [vertical instability with walls and coils](vertical-stability.md),
  [field and superconductor of the coils](magnets.md),
  [forces and stresses of the coils](coil-stress.md),
  [power, pulse, mass and cost of a plant](power-plant.md),
  [tritium breeding and neutrons at the coils](shield.md),
  [public equilibria and coil sets](public-configurations.md)
- [Fluid transport in three dimensions](transport-3d.md) from the axis to the wall,
  [drift kinetics along open field lines](edge-line-kinetics.md)
- [Edge physics](edge-physics.md),
  [divertor detachment](divertor-detachment.md),
  [height of the edge barrier](edge-barrier.md),
  [loads of wall and divertor in 3D](wall-loads.md),
  [trace impurities on a prescribed background](edge-impurities.md) and
  [their benchmarks](edge-impurity-benchmarks.md),
  [reacting and partially ionized plasmas](reacting-partially-ionized.md),
  [radiation](radiation.md), [QED and radiation collisions](qed-radiation.md),
  [nuclear reactions](nuclear-reactions.md), [gravity and dark matter](gravity.md),
  [electron-positron plasmas](pair-plasmas.md),
  [quantum plasma](quantum-plasma.md),
  [space plasmas](space-plasmas.md), [extensions](extensions.md)
