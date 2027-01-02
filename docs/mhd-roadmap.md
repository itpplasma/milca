# Magnetohydrodynamics: state and roadmap

One order of work for equilibrium, stability, derivatives, error bands and
nonlinear evolution. Details and gates stay in the linked plans. The [main roadmap](../ROADMAP.md) items are P1b
(nested surfaces), P1e (stability), P1f (resistive evolution) and P1i (islands).

## Main path

\[
\text{coils, profiles}\;\to\;\text{equilibrium}\;\to\;\text{field in flux coordinates}\;\to\;
\text{stability operator}\;\to\;\text{growth rate, bound, derivative}
\]

| Part | In use | State |
|---|---|---|
| Axisymmetric equilibrium | `grad_shafranov`, `gs_spline`, `gs_free_boundary` | fixed and free boundary, derivatives for coil currents and profiles |
| Nested 3D equilibrium | `spline_fourier_map` and `_trust`, `_free_boundary`, `_sensitivity` | fixed and free boundary, prescribed current, derivatives for edge, profiles and coils |
| Equilibrium with islands | NN2 (`nonnested_coupled`), its reduction (`reduced_mhd`), MRxMHD (`mrx_*`) | coils in, box boundary. MRxMHD agrees with SPECTRE within 1e-4 mm on the helical-axis case |
| Linear stability, nested | `ideal_flux`, `vacuum_family`, `thin_wall`, `resistive_families`, `local_ballooning` | ideal, resistive, viscous, free edge, ideal and resistive walls with ports, flow, drifts, ballooning |
| Linear stability with islands | `reduced_mhd`, `vrmhd_*`, `mrx_equilibrium`, `island_ballooning` | reduced MHD, full MHD in a straight cylinder, relaxed regions, ballooning on field lines |
| Nonlinear evolution | `reduced_mhd` and `vrmhd_*`, programs `reduced_tearing`, `helical_evolution`, `toroidal_evolution` and `stellarator_evolution` | tokamaks and stellarators, pressure, bootstrap current, viscosity, saturated islands. Visco-resistive full MHD in a straight cylinder, a torus and a stellarator |

Codes agree with this path within 1 % on LHD, W7-X, W7-A and the precise quasi-axisymmetric (QA) stellarator. Rows above
1 % are open in the [benchmarks](stability-benchmarks.md).

## Structural defects

The solvers in the table share leaves, sparse algebra and Newton drivers. The parts around them do not fit together yet.

| Defect | Evidence |
|---|---|
| Code without a program | about a fifth of the modules of `src/mhd` is used by no program in `app`. They are independent checks (`nonnested_relax`, `nonnested_beltrami`), references for tests or features without an input file (derivatives of reduced and resistive MHD, `resonance_range`, `response_*`) |
| No equilibrium type for all solvers | `mhd_stability` takes a native equilibrium through a VMEC file. The direct route (`import/spline_fourier_flux.f90`) serves the derivatives in the coils. Island states have their own readers |
| Oversized units | `spline_fourier_map.f90` above 3600 lines |
| Plans in several files | P1 items, stages S, B, MD, EB and RI in four documents |

Copied text is small: 0.9 % of the lines repeat a block of twelve lines. The duplication is one of methods, not of lines.

## Roadmap

Each step ends with its gate. A to C run in this order. D to G need B2 and are independent of each other.

### A. Verified numbers

| Step | Content | Gate |
|---|---|---|
| A1 | repeat the M3D-C1 cases with the toroidal field free at the wall: circular and rotating torus, ellipse, W7-A, resistive QA, resistive wall | every row verified, accepted or open with its cause ([rule](error-control-strategy.md#comparison-of-two-results)) |
| A2 (done) | quasi-helical case: mode table along the helical coupling, equilibrium that is itself unstable in its field period | band of the equilibrium below 1 %, or the cause documented |
| A3 | growth rates of island states against M3D-C1 and JOREK. The states agree [within 0.7 %](../benchmarks/island-pressure-jorek/README.md#m3d-c1). Done for a [saturated tearing mode](reduced-mhd-nn2.md#growth-rates): eigenvalue equal to the oscillation of the evolution to 0.1 %, frequency inside the spread of JOREK. Open: a code that gives the rate itself | extrapolated in viscosity and resistivity, 1 % |

### B. One structure

| Step | Content | Gate |
|---|---|---|
| B1a (done) | free boundary without stellarator symmetry in `spline_fourier`, removal of the map on triangles with its free boundary | an asymmetric free boundary agrees with the map on triangles, whose values stay in the test |
| B1b (done) | stability of states without stellarator symmetry from VMEC, GVEC and MILCA, for up-down asymmetric tokamaks | a symmetric state with moved angle origins keeps its growth rates, an asymmetric tokamak agrees with an independent code |
| B2 (done) | two interfaces, by the data a method needs. Nested states of VMEC, GVEC and MILCA are a `flux_equilibrium_t`: flux coordinates, rotational transform, pressure and their derivatives at a point. States with islands are an `equilibrium_field_t`: field and pressure at a point. No method accepts both, so there is no common parent, and the compiler refuses a state without the data. Derivatives of a growth rate run through `sf_flux_pullback` and `rm_eigenvalue_gradient` to coils, boundary and profiles | same growth rate from the state in memory and from its VMEC file (1e-11), derivative of a growth rate for a coil current equal to re-solved differences for a nested (2e-8) and an island state (2e-7) |
| B3 (done) | removal of the superseded solvers. The flux map (`flux_map_3d`), the relaxation (`nonnested_relax`) and the Beltrami solve (`nonnested_beltrami`) stay as independent checks | no module in `src` without a program or a planned step |
| B4 (done) | solver logic from `nested_equilibrium.f90` into the library: `milca_nested_solver` for fixed and free boundary, `milca_nested_current` for a prescribed current | unchanged goldens, no procedure above 150 lines in the files touched |

### C. Equilibrium

| Step | Content | Gate |
|---|---|---|
| C1 (done) | [smooth state](spline-fourier-map.md#smooth-state) of a plasma that is unstable with the periodicity of the machine | QA at 1 %: force error 9e-3, 2e-3, 1e-3 on three levels, growth rate as in VMEC++ within 1e-3. Quasi-helical case at 5 %: growth rate within 0.3 % for three starts, force error 0.02 in thin layers of the held modes |
| C2 (done) | islands in real coils at finite pressure: [W7-X with 5/5 islands](../benchmarks/coil-box-w7x/README.md#pressure-against-the-nested-state), limit of small islands against the nested state (RI6, OI7) | O phase as in the coil field, transform within 0.35 % of the nested state, pressure within 0.11 kPa rms of 50 kPa for s < 0.5 |
| C3 (done) | free plasma boundary with islands beyond the box, MRxMHD in the boundary-integral exterior ([#553](https://github.com/itpplasma/milca/pull/553)) | [W7-X vacuum field](../benchmarks/mrxmhd/README.md#vacuum-field-against-biot-savart) within 1e-4 of Biot-Savart: 4.4e-5 and 4.1e-5 rms in the two regions of the plasma |
| C4 (done) | nested states whose axis is no function of the toroidal angle, such as a figure-eight: [sections normal to a curve](spline-fourier-map.md#sections-normal-to-a-curve) with a fixed boundary. Open where a use needs it: free boundary and stability | rotating ellipse as in cylindrical coordinates (energy 2e-12), figure-eight as in GVEC (energy 3e-11, field on the edge 3e-5) |
| C5 | shielding currents at rational surfaces in the nested solver, tokamaks with resonant perturbations and stellarators: [steps CS0 to CS7](current-sheet-equilibrium.md#9-plan-for-the-toroidal-solver) | analytic pinch cases at the order of the splines, SPEC, SPECTRE, `milca_mrxmhd` and the spline-Fourier map within 1 % of each other on them, then every ideal observable of GPEC and `gs_response_3d` within 1 % on three tokamaks |
| C6 (after C5) | near-axis expansion: (a) start map from axis, elongation and triangularity, (b) design mode with the expansion to second order held at the axis and a free edge at given edge flux, then a solve at fixed edge. At a fixed edge the axis is part of the solution and cannot be prescribed | (a) fewer Newton steps or fewer folded starts than the present start on the device decks, else dropped. A converged axis alone saves 3 of 8 steps on a tokamak. (b) transform on axis and magnetic well of precise QA and QH against the expansion, as in [DESC](https://arxiv.org/abs/2506.05170) |

### D. Linear stability

| Step | Content | Gate |
|---|---|---|
| D1 (done) | mode family n = 0 with a resistive plasma, wall with openings and shorted coils, vertical stability | wall currents at low aspect ratio (7e-6), growth rate of an elongated tokamak in the limit of large radius (6e-4) |
| D2 (done) | [feedback coils](stability-benchmarks.md#feedback-coils): flux loops drive coils with a complex gain per mode family, scan of amplitude and phase, kinks of a tokamak and of a rotating ellipse | shorted coils at zero gain (1e-10), vertical instability against filaments (5e-5), shift of the rates by a loop on its own coil (3e-4 of the gain) |
| D3 (done) | full-MHD growth rates on island states, not only reduced MHD: `helical_evolution` in a cylinder, in a [torus](stability-benchmarks.md#tearing-mode-of-a-torus-in-full-mhd) from the approach to the saturated state | [saturated island against reduced MHD](stability-benchmarks.md#tearing-mode-of-a-cylinder-in-full-mhd), decay rate within 1 % |
| D4 (done) | large mode tables: [real matrices](stability-flux-coordinates.md#real-matrices) for equilibria with stellarator symmetry have a quarter of the entries, so four times larger tables fit the 32-bit index | precise QA with \|n\| <= 13, 686 harmonics, on 24 cells: 6 min on 64 cores, 159 GB, eigenvalue as on 10 cells (1e-4) |

### E. Error bands

Steps EB1 to EB5 of the [error strategy](error-control-strategy.md#error-bands-of-magnetohydrodynamic-results): algebraic
error, discretisation error and two-sided bounds of ideal eigenvalues are done. Nested equilibria keep an estimate instead of a proof (EB5).
Island states (EB4) are measured by refinement.

### F. Derivatives

Steps MD1 to MD9 of the [derivative plan](differentiability.md#plan-for-magnetohydrodynamics), of which MD8 is step H2. Done: edge field of nested states with
magnetic sensors of [TIAGO](#division-of-work-with-tiago), displacement and field of the edge of an ideal plasma in
[external fields that break the symmetry](stability-flux-coordinates.md#free-plasma-edge), used by TIAGO to infer displaced coils. Resistive walls, closed or with openings, and shorted coils are part of the growth-rate gradient. Resistive and viscous modes have it too, with a fixed and a free edge, flow and ion drift. The edge field of an eigenmode is available for TIAGO. NN2 has the adjoint of a state in
external field, boundary data, source, transport and current. The growth rate of a plasma with free edge has the derivatives in every
coil point and current, [checked on displaced coils](../benchmarks/coil-tolerances/README.md), and in the position of walls, closed or with openings, and of shorted coils. The field of states with islands on a surface around them has derivatives in the data of the state. Gate: the three examples there, optimisation, tolerances and TIAGO inversion.

### G. Nonlinear evolution

| Step | Content | Gate |
|---|---|---|
| G1 | [time steps of reduced MHD](reduced-mhd-nn2.md#evolution) on the NN2 mesh, reusing its residual and Jacobian. Done | linear phase equal to the growth rate to 5e-5, saturated island equal to the steady solver to 1e-6 |
| G2 | full MHD in a cylinder: `helical_evolution`, done. Stellarators in reduced MHD: `reduced_tearing` starts from [nested surfaces of any shape](reduced-mhd-nn2.md#nested-equilibrium-as-initial-state) | tearing mode to saturation against JOREK and M3D-C1 |
| G3 (done) | large parallel heat conduction: the direct factorisation needs no preconditioner. [Island with bootstrap current](reduced-mhd-nn2.md#bootstrap-current) at chi_par/chi_perp = 1e10 | 2 to 5 Newton steps at ratios from 1e2 to 1e14, island flux within 1.5e-3 of the cylinder |
| G4 | neoclassical tearing modes: bootstrap current that follows the pressure in the island, in Ohm's law of NN2 and of its evolution. Done: [current (k.grad p) B](reduced-mhd-nn2.md#bootstrap-current) in both models with derivatives, k from the [formula for quasi-symmetry](bootstrap-current.md), drive of an island equal to an independent cylinder solution to 0.5 %, and that one approaches the modified Rutherford equation, 2.5 % below it at the smallest critical width. The program `reduced_tearing` evolves a mode with pressure and bootstrap current. `coil_box_equilibrium` holds a stellarator with bootstrap current in its coils with a free boundary, with the current and transform within 0.7 % of the [nested state](equilibrium-nonnested-nn2.md#nested-equilibrium-as-input). Next growth and saturation against JOREK. | saturated width in a slab as in [Balkovic et al. 2024](https://doi.org/10.1088/1361-6587/ad97dd) and the modified Rutherford equation, (2, 1) mode of a tokamak against M3D-C1, then a quasi-symmetric stellarator |

G4 gives drive and saturation. The smallest island that grows depends on [drift kinetics, diffusion and rotation](island-kinetics.md).

Nested solvers get no time evolution, because reconnection breaks their surfaces.
They keep the steady ideal states and their stability.

## Needs of a stellarator

Everything that magnetohydrodynamics has to provide to optimize, assess and reconstruct a stellarator plasma. D means
derivatives in coils, boundary and profiles.

| Need | Used for | State | Step |
|---|---|---|---|
| free-boundary equilibrium with bootstrap current | all three | done, D | |
| quasi-symmetry, magnetic well, Mercier and ballooning limits | optimize | done, D | |
| ideal, resistive and wall modes, all mode families | optimize, assess | done, D | H7 |
| pressure limit from growth rates | optimize, assess | done, D | |
| resonant error field, island width | tolerances | done, D | |
| spread of growth rates from coil errors | tolerances | done to second order, with and without the symmetry of the coils | H2 |
| equilibrium with islands and pressure in real coils | assess | done, D, [W7-X](../benchmarks/coil-box-w7x/README.md#pressure-against-the-nested-state) | C2 |
| growth rates of stellarators with islands | assess | reduced MHD done, [saturated island of an ellipse](stability-benchmarks.md#saturation-of-a-tearing-mode) stable, [W7-X in its coils](../benchmarks/coil-box-w7x/README.md#growth-rates-of-the-box-state) runs. Open: convergence there, the rate falls from 5.6e4 to 6.4e3 1/s with the mesh | S9b |
| tearing mode up to saturation | assess | reduced MHD done in tokamaks, [in a stellarator](stability-benchmarks.md#saturation-of-a-tearing-mode) without a second code | G2 |
| pressure-driven modes up to saturation, whether a linear limit is a hard one | assess | [linear rates and saturation](stability-benchmarks.md#pressure-driven-modes-of-a-torus-in-full-mhd) of a tokamak done | H4 |
| full MHD in a torus with islands: compression and parallel flow | assess | cylinder and axisymmetric torus done up to saturation, linear modes and saturated island of [stellarators](stability-benchmarks.md#tearing-mode-of-a-rotating-ellipse-in-full-mhd) done | H3 |
| neoclassical tearing modes: smallest island that grows | assess | drive, saturation and [own drift kinetics](island-kinetics.md) done. Open: rotation and turbulent diffusion of narrow islands | I8, I9 |
| rotation against an error field: shielding or penetration | assess, tolerances | reduced MHD [done](stability-benchmarks.md#penetration-of-an-error-field) | H5 |
| Alfven eigenmodes and their drive by fast ions | assess | [linear, axisymmetric drive](alfven.md) | outside this plan |
| pressure of fast ions along and across the field | assess, reconstruct | equilibrium [done](spline-fourier-map.md#anisotropic-pressure), D. Ideal and resistive modes and those with a free edge [done](stability-benchmarks.md#hessian-of-the-map-energy). Growth rates of ideal and resistive modes with [D](stability-flux-coordinates.md#derivatives-of-the-growth-rate) | H6 |
| signals of magnetic sensors and MSE, nested and with islands | reconstruct | done, D | |
| response to coils that break the symmetry | reconstruct, tolerances | done, D in the coils and in the equilibrium. Harmonics resonant inside the plasma: [range](resonance-range.md#equilibria-of-any-shape) without D | C5 |
| plasma current that still diffuses | reconstruct | done with [`current_diffusion`](current-diffusion.md), D | H8 |

### H. Open needs, in this order

| Step | Content | Gate |
|---|---|---|
| H2 (done) | [second derivatives](../benchmarks/coil-tolerances/README.md) of growth rate and resonant field along any direction (MD8), mean and spread for random coil errors | curvature from derivatives and from rates within 2.3 % along the steepest direction, four random pairs of coil sets, two more without symmetry |
| H3 (done) | [`toroidal_evolution`](vrmhd-torus.md#program) with toroidal harmonics about an axisymmetric state, [`stellarator_evolution`](vrmhd-torus.md#mapped-torus) on the mapped torus | linear rate within 0.06 % of the flux-coordinate solver in a torus and 0.6 % in a [rotating ellipse](stability-benchmarks.md#tearing-mode-of-a-rotating-ellipse-in-full-mhd). Energy of the saturated island of the torus within 0.2 % of the cylinder. The [ellipse saturates](stability-benchmarks.md#tearing-mode-of-a-rotating-ellipse-in-full-mhd), its energy changes by 2 % from 6 to 10 `modes` |
| H4 (done) | `toroidal_evolution` for a pressure-driven mode, which reduced MHD without parallel flow suppresses, above the ideal limit | growth rate of the linear solver, energy balance, two resolutions |
| H5 (done) | [reduced MHD with a rotating plasma and a static error field](stability-benchmarks.md#penetration-of-an-error-field) | threshold within 2.8 % of a cylinder, of which 2 % vanish with (a/R_0)^2 |
| H6 (done) | [pressure with two components](spline-fourier-map.md#anisotropic-pressure) in the nested solver, fixed and free boundary | divergence of the stress tensor falls to 2e-4 of the magnetic pressure gradient, isotropic limit exact, derivatives within 2e-8, ideal, resistive and free-edge modes within 1e-4 of the straight pinch, shift by the anisotropy within 0.5 mm of ANIMEC at 50 mm |
| H7 (done) | [family n = 0 plus multiples of the periods](stability-benchmarks.md#external-kink-with-a-resistive-wall) with free edge, wall and resistive plasma | closed against triangulated wall within 0.1 %, limits without a wall and with an ideal one within 0.3 % |
| H8 (done) | [current diffusion](current-diffusion.md) between equilibria, with bootstrap current, program `current_diffusion` | decay of the current in a cylinder, \(5.783\,\eta/a^2\), within 5e-6. Bootstrap current of the nested solver within 0.12 %. [Derivatives](current-diffusion.md#derivatives) equal to differences |

### I. Islands and transport

Each result carries the range over the mechanisms it does not resolve. The steps narrow this range where it matters.
Cases, runs and results are in [plasma-islands](prediction-roadmap.md#repositories), the use in predictions in the
[prediction roadmap](prediction-roadmap.md).

| Step | Content | Gate |
|---|---|---|
| I1 (done) | [range between shielded and open resonances](resonance-range.md) of any nested equilibrium with its [tearing matrix](resonance-range.md#equilibria-of-any-shape) | rotating resistive cylinder and stellarator inside the range, tearing matrix from Bessel functions and Newcomb's equation |
| I2 (done) | thin relaxed region around a resonance between two ideal surfaces, in the [Newton solve of the spline map](current-sheet-equilibrium.md#relaxed-region), its width from the [balance of the island currents](resonance-range.md#saturated-island) | classical islands of 311 cylinders within -14 to +7 % of small-island theory (90 %), which published and own time evolution confirm within 2 % and 4 % |
| I3 (done) | [bootstrap current and fluxes from drift kinetics](bootstrap-current.md#drift-kinetics) on any nested equilibrium in memory with ambipolar electric field, one angle or a formula for symmetric fields | SFINCS in W7-X and two quasi-symmetric stellarators, NEO-2 in a tokamak |
| I4 | [steady temperatures](profile-transport.md) and density from drift-kinetic fluxes, ambipolar electric field and turbulence laws as separate terms, for [stellarators from field lines](profile-transport.md#stellarator-turbulence), [diffusion of the current](current-diffusion.md), and their [steady state with the equilibrium](steady-plasma.md), done. Open: kinetic electrons in the stellarator law | 1D limits, energy balance, published discharges with open data |
| I5 | island width from [current gradient, pressure and bootstrap current](resonance-range.md#saturated-island) of any nested equilibrium and [relaxed regions that hold these islands](current-sheet-equilibrium.md#relaxed-region), done. Open: coils, strength of the curvature term | 42 driven islands of the reduced equations within -5 to 0 % in width (90 %), tearing mode of a torus with aspect ratio 3 and 10, also with bootstrap current, within the range |
| I6 | islands with nested surfaces and profiles of their own. [Helical core](../benchmarks/helical-core/README.md) of a tokamak without island done, open: the (1, 1) island, for which [thin relaxed regions fail](current-sheet-equilibrium.md#relaxed-region) | published scan in the safety factor, VMEC++ within 2 % at the finest grids, onset of the linear mode |
| I7 (done) | [ideal, resistive and kinetic layers](kinetic-layer-response.md) in one matching (`gs_response_3d`) | KAMEL in a cylinder |
| I8 | [drift kinetics across an island](island-kinetics.md) in tokamaks and quasi-symmetric stellarators, done. Open: fields without symmetry, rotation of the island from its force balance, diffusivity of a narrow island, an input with a range | wide and narrow island, rigid rotation, trapped fraction of `dk_mono`, exact guiding-centre orbits (1e-7), [markers on resolved orbits](island-kinetics.md#independent-calculation) at \(\nu_*=0.05\) within their error of 0.04. The [published threshold](island-kinetics.md#published-threshold) by orbits alone is not reproduced by any single assumption of the paper |
| I9 | the lost bootstrap and the polarisation current in the [balance of the island currents](resonance-range.md#saturated-island) of any nested equilibrium, done for a given rotation. Open: size of the polarisation current against published limits | marginal widths of DIII-D inside the measured range for some of the assumed diffusivities, of NSTX a factor of 3 too narrow |

### V. Models that check each other

Where the ranges of two models overlap, their difference is a test. The [verification chain](verification-chain.md) lists every such pair with the
common quantity, the common range, the tolerance from the errors of both and the test. A model without a partner in some part of its range is
marked there as unchecked.

| Step | Content | Gate |
|---|---|---|
| V1 (done) | table of pairs in machine-readable form, checked against the registered tests, with a generated page | every model of the [confidence table](model-confidence.md) has a pair or is marked |
| V2 (done) | missing pairs, in the order of their weight in the predictions. [Remaining gaps](verification-chain.md#gaps) need models that do not exist yet | tests that fail on a flipped sign or a dropped term |

## Division of work with TIAGO

[TIAGO](https://github.com/itpplasma/tiago) infers plasma states from diagnostic signals. MILCA computes the states and their
derivatives and contains no sensor model, no calibration and no posterior of a discharge.

| Part | TIAGO at 8ff4d42 | MILCA | Work |
|---|---|---|---|
| Magnetic sensors | flux loops, Rogowski coils, probes. Plasma field outside from field and shape of the boundary by virtual casing, with derivatives | field and shape of the boundary | done for [nested states](spline-fourier-map.md#field-on-the-plasma-edge) with JVP and VJP. [Eigenmodes](stability-flux-coordinates.md#free-plasma-edge) done without a wall. [Islands](../benchmarks/tiago-provider/README.md#states-with-islands) done, with field and vector potential on a closed surface around them. No loop integral or virtual casing of an equilibrium in MILCA |
| Local and line-integrated diagnostics | Thomson, ECE, interferometer, MSE, XICS, CXRS, soft X-rays on `real_space_state_t`: position and \|B\| over flux label and angles, with parameter derivatives | nested and island states | adapter from the two equilibrium types of B2 to `real_space_state_t`. Islands need a label from the field lines, which TIAGO has (`tiago_field_line_labels`) |
| Fit and uncertainty | Levenberg-Marquardt, Laplace covariance, several local modes, NUTS | JVP and VJP | none in MILCA |
| Free-boundary derivatives | differences of re-solved VMEC++ states | exact, for currents, coil points, profiles and flux | MILCA as provider replaces the differences |
| Island width and phase | uses libneo | uses libneo, derivatives of the periodic orbit | done: `neo_island_measure` of libneo. A line circulates once its poloidal angle passes \(2\pi\) relative to the island |
| Field of straight coil segments | field and vector potential, vectorised over the points | the same with first and second derivatives per point | none. The common part is one closed formula, and the two loops serve different uses |

`benchmarks/tiago-provider` holds the adapters. It fits an island amplitude to MSE angles and gives the signals
of magnetic sensors outside a nested equilibrium with their derivatives. TIAGO
[reconstructs](../benchmarks/tiago-provider/README.md#reconstruction-from-magnetic-signals) coil currents, profiles and flux from them.

## Completion

- One program takes coils and profiles to an equilibrium with or without islands, and one takes that state to growth rates.
- Each result has a measured error band. The ideal eigenvalue has two-sided bounds.
- Derivatives of all of them in coils, profiles and error fields drive the three examples.
- A tearing mode evolves to saturation in a tokamak and in a stellarator.
- No open row in the benchmarks and no superseded solver in `src`.
