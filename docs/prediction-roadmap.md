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
| EP4 (done) | [0-D balance](model-ladder-plan.md#0-d-balance) with fusion power, radiation and scaling laws, exact derivatives for the budget | published ITER reference point (430 MW and 3.65 s against 400 to 500 MW and 3.7 s) with the [chain](../doc/user/quantities/index.md) `iter-burn`, gain of a loop against its exact value |
| EP5 (tested, not adopted) | generalised law: Gaussian process about the power law. Far from the data it returns to the power law | failed: error on left-out devices 0.24 to 0.27 against 0.23 of the power law, on left-out blocks of discharges of known devices 0.135 against 0.143 |
| EP6 | profiles \(T(r),n(r)\) instead of scalars: exact power and particle balance, neoclassical flux computed (I3, I4), only the remaining flux learned in dimensionless variables | one time slice against measured points: reduced \(\chi^2\), rms and cost next to integrated modelling and polynomial fits. Then devices left out |
| EP7 | simulations as second source: gyrokinetic or quasilinear flux as prior mean, measurements correct it | gain over EP6 on left-out devices, bias of the simulation recovered on a synthetic case |
| EP8 | rotation, bootstrap current and island widths with the range of [resonant shielding](resonance-range.md) | published discharges inside the range, or the reason |
| EP9 | design of experiments: discharge or measurement with the largest gain for a target | choice confirmed on discharges already published |
| EP10 (done) | [cost of progress](cost-model.md): money and work spent per part of plasma physics, marginal cost of a better model, a faster code or better evidence, change by AI | ranking of steps by narrower band per euro that survives the errors of its inputs |

Flexible models without a law behind them fail outside their data. In a [public study](https://doi.org/10.5281/zenodo.23145187)
of the tokamak set a random forest beats the power law by 29 % on known devices and has twice its error on unknown ones. The
similarity constraint gave the smallest error for devices larger than all others. EP6 and EP7 therefore keep the constraint and
the balances exact. A smooth correction common
to all devices (EP5) does not transfer to a new one. The scatter between devices therefore points to quantities the
database does not hold, such as profiles, rotation and impurities, or to differences between the measurements.

## Repositories

| Repository | Content |
|---|---|
| MILCA | every model with its coefficients, derivatives and errors: first principles, reduced, empirical. Fits of coefficients common to many devices |
| [TIAGO](https://github.com/itpplasma/tiago) | state of one concrete discharge from its signals: sensor models, calibration, posterior |
| [plasma-prediction](https://github.com/itpplasma/plasma-prediction) | open data over all experiments, inputs, runs and results of EP2 to EP9 |
| [plasma-islands](https://github.com/itpplasma/plasma-islands) | published cases, inputs, runs and results of [I1 to I7](mhd-roadmap.md#i-islands-and-transport) |

The two project repositories hold no solver and stay private until their first publication. A step reads data there and
changes models here.
