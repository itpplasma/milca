# Format of the knowledge tables

One Fortran namelist file per topic. `core.nml` holds the quantities that several topics share. A name is lower case with
underscores, at most 32 characters and unique over all files. Texts are short, precise and without semicolons.

## quantity

```fortran
&quantity name = 'ntv_torque', label = 'torque of a non-axisymmetric field', symbol = 'T_{NTV}', unit = 'N m',
    tokamak = 0.1, 10, stellarator = 0, 0, measured = 'D', how = 'change of rotation after the field is switched on' /
```

`unit`: product of units with integer or decimal powers, `kg m^2 s^-2`, `1` for a number. Known: m s kg A K mol rad 1, N J W Pa V T
Wb C F H ohm Hz eV keV MeV MA MW MJ kA kV cm mm GW ms e19 (10^19) e20. `tokamak`, `stellarator`: usual lower and
upper value in present large devices and planned reactors, for other plasmas see [plasma](#plasma), omitted where unknown or without meaning. `measured`: accuracy class
of the best usual measurement, blank if it is not measured. `how`: the measurement. `constant`: value of a constant of nature.

## relation

```fortran
&relation name = 'ntv_torque_1nu', target = 'ntv_torque', label = 'braking in the 1/nu regime', kind = 'power',
    source = 'pressure', 'db_over_b', exponent = 1, 2, coefficient = 1,
    link = 'causal', evidence = 'derived', accuracy = 'D', configuration = 'tokamak',
    range_of = 'collisionality', range_lo = 1e-3, range_hi = 0.1, valid = 'text',
    model = 'NEO', milca = 'module or program', codes = 'NEO-2, NEO-RT', limit = 'experiment: field inside not measured',
    contradiction = 'text', shared = 'plasma_response', derivation = 'ntv_torque_1nu' /
```

| Field | Values |
|---|---|
| kind | `power`: target = coefficient times the product of source^exponent. `sum`: target = sum of exponent times source, equal units. `bump`: target = 1 + height exp(-((u - centre)/width)^order), u the `power` law of the sources. `function`: a formula in `formula`, with `exponent` its local exponents at usual values |
| coefficient | in SI units and constants for relations with `dimensional = T`, which are checked for their dimensions, else in the units of the quantities. 0 if only the scaling is known |
| curvature, about | extra factor exp(curvature ln(source/about)^2) of a relation with one source, for laws that bend |
| link | `definition`, `constraint` (no direction by itself, such as force balance), `causal`, `correlation` |
| evidence | `definition`, `proven` (theorem), `derived` (from a model, name the assumption in `valid`), `simulated`, `empirical`, `assumed` |
| accuracy | relation against reality, one standard deviation: `A` 1 %, `B` 5 %, `C` 20 %, `D` factor 2, `E` factor 10, `?` unknown. Exact definitions: `0` |
| sigma | measured standard deviation of ln(measured/relation) on cases outside of the fit. Replaces the class in chains |
| configuration | `both`, `tokamak`, `stellarator` |
| range_of, range_lo, range_hi | quantity and range in which it was tested. Repeat up to 8 entries as arrays |
| model | node of `doc/user/model-graph.md`, such as `NEO`, `MHD`, `GK`, `EMP` |
| milca | program or module in MILCA that delivers it, blank if none |
| codes | other codes, open source or known from publications |
| limit | what keeps us from more confidence: `theory:`, `numerics:`, `inputs:`, `experiment:` or `nothing:` and the reason |
| contradiction | published disagreement with experiment or between models |
| shared | common cause of errors with other relations, one word |
| derivation | check in `derivations/<topic>.f90` that proves exponents or coefficient |

Several relations may have the same target: alternatives to choose from. Mark the usual one with `default = T`.

## model

```fortran
&model name = 'MHD', label = 'magnetohydrodynamics', topic = 'validity of ideal MHD at low collisionality',
    limit = 'theory: text', argument = 'text', contradiction = 'text', next = 'the experiment or calculation that would settle it' /
```

Why the model is used, what limits it, and the next step. Several entries per node are possible.

## adjustment

An input that calculations set away from its physical value.

```fortran
&adjustment name = 'mhd_resistivity', model = 'MHD', quantity = 'resistivity', factor = 10, 1000, reason = 'numerics',
    sensitivity = 'strong', exponent = 0.6, text = 'thin layers are not resolved at the physical value',
    consequence = 'growth rates and times do not transfer' /
```

| Field | Values |
|---|---|
| factor | used over physical value, lower and upper |
| reason | `numerics` (cost, resolution), `missing_physics` (stands for an effect the model lacks, name it in `text`), `fit` (chosen to match an experiment), `convention` |
| sensitivity | of the result: `none`, `weak`, `strong`, `unknown`. `exponent`: of the result in this input, if known |
| consequence | what of the result remains valid and what does not |

Agreement with an experiment after an adjustment counts as fitted: its claim has `independent = F`.

## claim

One result of one publication for one relation or model.

```fortran
&claim supports = 'ntv_torque_1nu', stance = 'contradicts', reference = '10.1088/0029-5515/52/8/083007', read = 'F',
    kind = 'experiment', devices = 'JET', points = 1, design = 'intervention', errors = 'none', test = 'comparison',
    independent = T, deviation = 4, text = 'calculated torque a factor 4 below the measured one' /
```

| Field | Values |
|---|---|
| stance | `supports`, `contradicts`, `limits` |
| reference | DOI, or blank with read = `K` |
| read | `F` read in part or full, `A` abstract only, `K` common knowledge without a source |
| kind | `proof`, `benchmark` (between codes), `experiment`, `database`, `review` |
| design | `intervention` (one actuator changed), `observation`, `none` |
| errors | `full`, `statistical`, `none` |
| test | `holdout`, `bayes`, `chi2`, `significance`, `comparison`, `none` |
| independent | F if the data were also used to fit the relation |
| deviation | measured over calculated, or 1 + relative scatter. 0 if not stated |

## reference

```fortran
&reference doi = '10.1088/0029-5515/52/8/083007', short = 'Sun 2012', title = 'full title' /
```

## law

What a published law of confinement means by its variables. Every relation for a confinement time that comes from a regression has one.

```fortran
&law relation = 'tau_mast', regime = 'H-mode', year = 2009, data = '97 H-modes of MAST', power = 'text', density = 'none',
    energy = 'thermal', overlap = 'none', published = 0.186, last_digit = 0.001 /
```

| Field | Values |
|---|---|
| regime | `H-mode`, `L-mode`, `I-mode`, `ohmic`, `saturated ohmic`, `negative triangularity`, `stellarator L-mode`, `stellarator high density`, `stellarator with shear`, `shearless stellarator`. A case that states another `regime`, or none, gets a warning |
| power | which losses are subtracted: dW/dt, fast ions, radiation |
| density, energy | `line average` or `volume average`, `thermal` or `total` |
| elongation | `volume` (volume over 2 pi^2 a^2 R), `area` (area over pi a^2) or `axes` (height over width) |
| overlap | laws that share data with it. They do not confirm each other |
| published, density_unit | printed coefficient in MA, T, MW, m, s and this unit of the density, by default 1e19 m^-3. 0 if none is printed |
| last_digit, step | last printed digit of the coefficient and of the exponents (0.01), for the error of the comparison |

Points, devices and scatter are in the claims, the range in the relation.

## printed

A value that a publication prints for a law, or a point of a figure. The test `confinement_laws` calculates it.

```fortran
&printed relation = 'tau_two_term', part = 'tau_pedestal', 'tau_core', reference = '10.1088/0029-5515/43/8/305',
    place = 'table I, ITER', source = 'plasma_current', 'magnetic_field', value = 15, 5.3, result = 3.93, last_digit = 0.01 /
```

`part`: relations of the terms of a sum. `reading`: relative error of reading a figure, or of inputs that are not printed.

## factor

Measured confinement of one configuration of a stellarator over one law. No relation uses it.

```fortran
&factor configuration = 'LHD, 3.75 m', law = 'tau_iss04', value = 0.67, error = 0.06, reference = '10.1088/1741-4326/aad611',
    read = 'A', place = 'table 1' /
```

## rung

A physics model as MILCA implements it. Only in `verification.nml`.

```fortran
&rung name = 'wells', field = 'neoclassical', level = 'reduced', configuration = 'both',
    label = 'trapped particles in the wells of a field line', confidence = 'neoclassical perpendicular transport',
    milca = 'wells_ripple, wells_kinetic', gap = 'no check with electric field' /
```

| Field | Values |
|---|---|
| chain | link in the prediction of a discharge, blank outside of it: `beam`, `wave`, `fuelling`, `fusion`, `transport`, `turbulence`, `current`, `equilibrium`, `stability`, `edge`, `scaling`. Each rung a to d of such a model needs a statement: a pair or a `gap` for b, an entry of `evidence` for a, c and d |
| field | `equilibrium`, `stability`, `islands`, `neoclassical`, `turbulence`, `waves`, `fast`, `edge`, `burn`, `disruption`, `foundation` |
| level | `exact` (solution in closed form), `principles`, `reduced`, `empirical` |
| configuration | `both`, `tokamak`, `stellarator` |
| confidence | up to 8 rows of the tables in `docs/model-confidence.md` that grade the model |
| gap | reason if the model has no pair, else what no pair covers. Required without a pair |

## pair

Two rungs in their common range ([method](../docs/verification-chain.md)). All differences and errors are relative.

```fortran
&pair name = 'ripple_line_integral', first = 'monoenergetic', second = 'wells', kind = 'limit', configuration = 'stellarator',
    quantity = 'radial diffusion of trapped particles', parameter = '\nu R/v', range_lo = 6e-5, range_hi = 2.5e-4,
    term = 'collisional layer at the trapping boundary, \(\sqrt\nu\)', neglected = 0.08, error = 0.01, 0.002, deviation = 0.07,
    cause = 'grows as the square root of the collision frequency', shared = 'field strength', test = 'model_pairs_ripple' /
```

| Field | Values |
|---|---|
| kind | `equations` (equal equations, other discretisation), `limit` (one model follows from the other in a limit), `fit` (formula fitted to solutions of the other model) |
| configuration | `both`, `tokamak`, `stellarator`, `symmetric` (quasi-symmetric field against the tokamak with equal equations) |
| parameter, range_lo, range_hi | up to 8 dimensionless parameters and the range covered by the test |
| term, neglected | what the reduced model leaves out and the size of it in the range, measured or from its order |
| error | numerical error of both models, from refinement |
| deviation | largest difference found, else the bound of the test |
| cause | shown cause of a difference above 1 % |
| shared | input or assumption common to both, whose error the pair cannot find |
| test | registered tests, up to 8 |

The verdict follows the [comparison rule](../docs/error-control-strategy.md#comparison-of-two-results) with
\(D\) = neglected + error(1) + error(2).

## evidence

Comparison of a model with an exact limit, another code or a measurement. Only in `evidence.nml`, in the order of the links of the chain.
Two models of MILCA are a `pair` instead.

```fortran
&evidence rung = 'neutron_3d', step = 'codes', against = 'OpenMC', quantity = 'largest wall load of a tokamak and ARIES-CS',
    deviation = 0.003, error = 0.0, 0.004, shared = 'triangulated wall', link = 'docs/neutron-load.md' /
```

| Field | Values |
|---|---|
| rung | name of a `rung` |
| step | `limits`, `codes`, `measurements` |
| against | limit, code with version where known, or device and number of cases. `published` if the code was not run by us |
| deviation | largest difference found, relative. A ratio of 1.5 is 0.5, one of 0.5 is 0.5 |
| error | of the model with its inputs, of the reference. With an exact reference the tolerance of the test, or the deviation if its order of convergence is shown. Left out if it is not stated, which makes the comparison undecided |
| cause, shared | as in `pair` |
| link, test | section of a page with inputs, script and result, or registered tests. One of them is required |
| blocked | reason why the comparison cannot be made and what it would need, in place of a deviation |
| needed | comparison that can be made and has not been, in place of a deviation. The rung is `missing` |

## plasma

Published values of one device in one kind of plasma. Only in `plasmas.nml`.

```fortran
&plasma device = 'WEGA', kind = 'small', configuration = 'stellarator', reference = '10.1063/1.2909160', read = 'F',
    quantity = 'density', 'heating_power', low = 1e17, 0.006, high = 1e18, 0.026, text = 'launched power' /
```

| Field | Values |
|---|---|
| kind | `small` (density below about 1e19 m^-3 or heating below 0.5 MW), `startup` (breakdown to the first closed flux surfaces), `large` |
| configuration | `tokamak`, `stellarator` |
| reference, read | DOI or address, `F` read in part or full, `A` abstract only |
| quantity, low, high | up to 16 quantities with their lowest and highest value in the units of `core.nml` |
| text | which power, density or temperature it is, limits given on one side only |

- `small`, `startup`: the usual range is the span of the values of at least two devices. Without it a chain refuses the quantity.
- `large`: the ranges of `quantity` hold. They have to contain every published value.
