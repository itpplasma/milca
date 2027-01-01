# Models that check each other

Two models with a common range of validity must agree there within their errors. The table of such pairs is
[`knowledge/verification.nml`](../knowledge/verification.nml), the generated page with one graph per field is
[models that check each other](../doc/user/quantities/verification.md).

## One pair

Models 1 and 2 deliver the same quantity as \(Q_1\), \(Q_2\) at the same dimensionless parameters. With the relative numerical
errors \(e_1\), \(e_2\) and the relative size \(\delta\) of the term that the reduced model neglects, they must obey

$$
\Delta=\Big|\frac{Q_1}{Q_2}-1\Big|\le D=\delta+e_1+e_2. \tag{1}
$$

| Kind of pair | \(\delta\) | Finds |
|---|---|---|
| equal equations, other discretisation | 0 | errors of either code |
| limit of a parameter \(\epsilon\) | from the order of the neglected term, \(\epsilon^p\), or its measured decrease with \(\epsilon\) | wrong terms and factors in the limit |
| formula fitted to solutions of the other model | error of the fit | wrong use of the formula, its range |

The verdict (verified, accepted, undecided, open) follows the [comparison rule](error-control-strategy.md#comparison-of-two-results).
A small \(\Delta\) within a large \(D\) is no agreement but an undecided pair.

## Chain of pairs

Let \(Q_0\) be an exact solution and \(Q_1,\dots,Q_n\) models with the pairs \((k-1,k)\), each checked in the range \(R_k\) of the
parameters. For one quantity at one point, to first order in the errors,

$$
\Big|\frac{Q_n}{Q_0}-1\Big|\le\sum_{k=1}^{n}D_k,\qquad\text{only in } R_1\cap\dots\cap R_n. \tag{2}
$$

Agreement is transitive only under these conditions:

| The chain proves | It does not prove |
|---|---|
| the equations of model \(n\) are solved correctly at points of the common range, within (2) | anything outside of \(R_1\cap\dots\cap R_n\), also if each pair is verified somewhere |
| the quantity compared | other quantities of the same models |
| differences between neighbours | errors that both share: Coulomb logarithm, field strength, profiles, an assumption of both |
| | that the first model describes the plasma |

The last link, model to measurement, has another error. With the numerical error \(D\) from (2), the error \(m\) of the
[physics model](model-confidence.md) and the input errors \(\delta\theta_i\),

$$
\Big|\frac{Q_n}{Q_\text{meas}}-1\Big|\le D+m+\sum_i\Big|\frac{\partial\ln Q_n}{\partial\theta_i}\Big|\,|\delta\theta_i|+e_\text{meas}. \tag{3}
$$

A chain of checks lowers \(D\) only. \(m\) needs measurements.

A prediction runs through different quantities, \(\ln x_i=\ln f_i(x)+e_i\). With \(A_{ij}=\partial\ln f_i/\partial\ln x_j\),

$$
\delta\ln x=(1-A)^{-1}e,\qquad|e_i|\le D_i. \tag{4}
$$

Known bounds add with \(|(1-A)^{-1}|\), statistical errors in squares. `plasma_chain` solves (4) for the relations in `knowledge/`.

## Results of the new pairs

Tests `model_pairs_*`, in the order of the weight in the predictions.

| Common quantity | Models | Range | Difference | Reason |
|---|---|---|---|---|
| fusion power | profiles, 0-D balance | \(T_b=5\) to 15.5 keV | 0-D 2 to 10 % above | curvature of \(\langle\sigma v\rangle/T^2\) over the profile |
| \(B\tau_E\) of similar plasmas | profiles at sizes 1 and 2 with equal \(\rho_*,\beta,\nu_*\) | gyro-Bohm and collisions | 1e-4, 1e-15 without collisions | Coulomb logarithms |
| exponent of \(\rho_*\) in \(B\tau_E\) | profiles, IPB98(y,2) | constant \(\beta,\nu_*\) | -3.00 and -2.69 | the law is not gyro-Bohm |
| bremsstrahlung | law of the profile solver, cross sections | 1.25 to 20 keV | 0.1 to 0.2 % | fit |
| alpha power to the ions | profile solver, friction on Maxwellian electrons | 5 to 20 keV, \(Z_\text{eff}=1\), 2 | 0.1 to 1.9 % above | alpha particle slower than the electrons only by a factor of 3 |
| bootstrap current | fitted formula, drift kinetics | \(\nu_{*e}=0.07\) to 0.35 | 1 % | |
| | | \(\nu_{*e}=1.9\) | formula 9 % below | range of the fit |
| parallel conductivity | fitted formula, drift kinetics | \(\nu_{*e}=0.07\) to 1.9 | formula 1 to 3 % above | fit |
| the same, \(\nu_{*e}\to0\), \(Z=1\) | relativistic kinetic equation, full collision operator of the drift kinetics | \(f_t=0.25\), 0.46, 0.75 | 3e-4, 4e-4, 6e-4 with the momentum returned in degree 1 | mesh |
| | | | 0.7, 1.7, 2.8 % below that with all degrees | degrees 3, 5, ... are missing |
| | fitted formula, full collision operator | | formula 4, 9, 20 % above | fit |
| growth of runaway electrons | law of the current quench, relativistic kinetic equation | \(E=1.2\) to 20 \(E_\text{eff}\) | with neon 9 to 18 % above, in hydrogen 15 to 21 % below | error of the law, stated as 20 % |
| effective ripple | field-line integral, drift kinetics | \(\nu R/v\to0\) | 4 and 7 % | collisional layer, extrapolated in \(\sqrt\nu\) |
| bounce time, action | \(\lvert B\rvert(\theta-N\varphi)\), tokamak with \(\iota-N\), \(G+NI\) | \(\epsilon=0.08\) | 4e-11 | |

Finer scans outside of the tests, inverse aspect ratio 0.15 unless stated:

- Bootstrap formula over drift kinetics for a density gradient alone: 0.90 at \(\nu_{*e}=2\), 0.85 at 10, 1.5 at 54. At \(\epsilon=0.3\) the conductivity
  formula lies 11 % above at \(\nu_{*e}=0.03\).
- At \(\nu_{*e}=0.013\) the drift-kinetic current changes by 3 % from 33 to 65 angles. 17 angles leave 6 %.

## Gaps

Ranked by the weight of the missing check in the predictions.

| Gap | Prediction | Needed |
|---|---|---|
| nonlinear gyrokinetic fluxes against the critical-gradient laws of the profile solver | fusion power | nonlinear flux tube with electrons |
| pedestal | fusion power | model of height and width |
| confinement law of stellarators against the profile solver | fusion power | profiles of the devices in the database |
| [drift kinetics of an island](island-kinetics.md#independent-calculation) at low collisionality | islands, disruption | agrees with markers on resolved orbits at \(\nu_*=0.05\), the published threshold is not reproduced |
| fast ions with finite orbits against slowing down on surfaces | fusion power, wall load | orbit losses with collisions |
| runaway electrons in stochastic fields against diffusion on surfaces | disruption | 3D fields of the quench |
| heat flux on a 3D wall against a flux-tube model | wall load | common case for both |
| time-dependent profiles against the steady state | fusion power | time stepping in the profile solver |

The generated page lists the gaps of every model.

## Evidence of a predicted discharge

Every model on the way from launched power and fuel to fusion power and loads passes four rungs: exact limits, a second model of MILCA,
other codes, measurements. The page [evidence for the models of a predicted
discharge](../doc/user/quantities/confidence.md) is written from the tables, gaps first.

| Rung | Filled by |
|---|---|
| a, limits | pairs with a model of level `exact` and `&evidence` with `step = 'limits'` |
| b, models | all other pairs |
| c, codes | `&evidence` with `step = 'codes'` |
| d, measurements | `&evidence` with `step = 'measurements'` |

- A model belongs to the page when its `&rung` names the link, `chain = 'beam'`. Links: beam, wave, fuelling, fusion, transport, turbulence, current, equilibrium, stability, edge, scaling.
- Nothing is left open without a word: each rung of such a model has a comparison or a text that says what is missing.
- The verdict of a comparison is that of (1), with the errors of the model and of the reference. An error that is not stated makes it undecided.
- The worst comparison of a rung decides, so that a success does not hide a failure.
- A comparison that cannot be made is an entry with its reason in `blocked`, one that nobody has made yet with its text in `needed`. Neither is passed.
- Comparisons stay in [`knowledge/evidence.nml`](../knowledge/evidence.nml) ([format](../knowledge/FORMAT.md#evidence)), also those that fail.
- Write the page: `plasma_tables confidence > doc/user/quantities/confidence.md`.

## Recipe for a new pair

1. Choose two models and one quantity that both deliver, and a point where the neglected term is small. Name the term and its order.
2. Look the models up in `knowledge/verification.nml` (`&rung`). Add a missing one with its row of the
   [confidence table](model-confidence.md).
3. Write a test that computes the quantity with both models from the same dimensionless input, prints both values and fails outside of (1). Refine
   each model once to get its error. Vary the parameter once to show that the difference falls with the expected order. An existing test
   counts if it does this.
4. Register the test with `add_test` and `milca_test_labels`, small ones as a case of `test/test_model_pairs.f90`.
5. Add one `&pair` with range, neglected term, both errors, the difference found and what both models share
   ([format](../knowledge/FORMAT.md#pair)).
6. Write the page: `plasma_tables verification > doc/user/quantities/verification.md`. The tests `verification_table` and
   `quantity_page_verification` check names, coverage and page.
7. A difference larger than \(D\) stays in the table as open. A defect gets an issue. Tolerances are not widened.
