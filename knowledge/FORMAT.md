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
upper value in present large devices and planned reactors, omitted where unknown or without meaning. `measured`: accuracy class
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
| kind | `power`: target = coefficient times the product of source^exponent. `sum`: target = sum of exponent times source, equal units. `function`: a formula in `formula`, with `exponent` its local exponents at usual values |
| coefficient | in SI units and constants for relations with `dimensional = T`, which are checked for their dimensions, else in the units of the quantities. 0 if only the scaling is known |
| curvature, about | extra factor exp(curvature ln(source/about)^2) of a relation with one source, for laws that bend |
| link | `definition`, `constraint` (no direction by itself, such as force balance), `causal`, `correlation` |
| evidence | `definition`, `proven` (theorem), `derived` (from a model, name the assumption in `valid`), `simulated`, `empirical`, `assumed` |
| accuracy | relation against reality, one standard deviation: `A` 1 %, `B` 5 %, `C` 20 %, `D` factor 2, `E` factor 10, `?` unknown. Exact definitions: `0` |
| sigma | measured standard deviation of ln(measured/relation) on cases outside of the fit. Replaces the class in chains |
| configuration | `both`, `tokamak`, `stellarator` |
| range_of, range_lo, range_hi | quantity and range in which it was tested. Repeat up to 4 entries as arrays |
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
