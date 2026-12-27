# Error budget of model chains

A calculation chains models: the field of the coils enters the plasma response, this the torque, this the rotation. The
budget shows how far each result can be trusted, on which link it rests and which better model or measurement gains
most. It uses the accuracy classes of [confidence in the physics models](model-confidence.md) and guides the design of a
simulation. [Best next measurement](next-measurement.md) extends it to nonlinear predictions and other devices.
The error band of a finished calculation comes from its solvers and [derivatives](differentiability.md).

## Method

Quantity \(x_i\) follows from others by a model with the relative error \(e_i\),

$$
\delta\ln x_i=e_i+\sum_j A_{ij}\,\delta\ln x_j,\qquad A_{ij}=\frac{\partial\ln x_i}{\partial\ln x_j}, \tag{1}
$$

so that

$$
\delta\ln x=(1-A)^{-1}e. \tag{2}
$$

Feedback, such as fusion heating, is part of \(A\). The errors \(e_i\) are independent with the standard deviation of their class:

| Class | A | B | C | D | E | ? |
|---|---|---|---|---|---|---|
| model against reality | 1 % | 5 % | 20 % | factor 2 | factor 10 | unknown |

A measured value of \(x_k\) with error \(\sigma\) corrects all quantities with the weights \(P_{ik}/(P_{kk}+\sigma^2)\), where
\(P\) is the covariance of (2). Equation (1) is linear in the logarithms, so results beyond a factor of 2 give the order of
magnitude only.

| Knowledge | Entry | Used in |
|---|---|---|
| model from first principles, or scaling law | `accuracy` | prediction, experiment |
| typical value, scatter over other experiments | `typical` | prediction, experiment |
| data-driven model of several inputs with physical constraints | `accuracy`, from devices left out of the fit | prediction, experiment |
| model with coefficients fitted to this experiment | `fitted` | experiment |
| measurement | `measured` | experiment |

A model and an independent typical value combine by their variances. A regression on the experiments that gave the
typical value is not independent of it, so only one of the two enters. [Scaling laws](scaling-laws.md) give their error on
devices left out of the fit, the `accuracy` of a data-driven model.

## Program

`model_budget INPUT` prints the error of every quantity and the steps that gain most, `model_budget INPUT mermaid` the graph.
A measurement that names its `evidence` is printed with its cost.
`model_budget INPUT choose` tries all combinations of the models listed for each quantity and prints those that no
other beats in cost and error. The input is a namelist ([examples](../examples/model-budget)). The exponents there follow from
the scalings named in each file. Classes that no source supports are assumptions.

## Rotation braked by a non-axisymmetric field

```mermaid
flowchart LR
    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111
    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111
    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111
    coil["field of the coils<br/>own 1 %, total 1 %"]:::firm
    pressure["pressure<br/>own 20 %, total 20 %"]:::fair
    temperature["ion temperature<br/>own 20 %, total 20 %"]:::fair
    field["field in the plasma<br/>own 20 %, total 28 %"]:::fair
    torque["braking torque<br/>own factor 2.0, total factor 1.9"]:::sand
    momentum["momentum confinement<br/>own factor 2.0, total factor 2.0"]:::sand
    rotation["rotation<br/>own 1 %, total factor 1.9"]:::sand
    er["radial electric field<br/>own 20 %, total factor 1.9"]:::sand
    coil -->|"1.00"| field
    pressure -->|"1.00"| field
    field -->|"2.00"| torque
    temperature -->|"2.50"| torque
    er -->|"1.00"| torque
    momentum -->|"1.00"| rotation
    torque -->|"-1.00"| rotation
    rotation -->|"1.00"| er
```

Green: below 10 %. Yellow: below 37 %. Red: above. Numbers on the arrows are the exponents \(A_{ij}\).

Largest gains for rotation, from factor 1.9

| One step alone | error after it |
|---|---|
| measure radial electric field to 20 % | 27 % |
| better model: braking torque to 20 % | factor 1.7 |
| better model: momentum confinement to 20 % | factor 1.7 |
| measure ion temperature to 5 % | factor 1.8 |
| better input: ion temperature to 5 % | factor 1.8 |
| measure braking torque to 20 % | factor 1.8 |

The torque amplifies the errors of the field and the temperature, and rests on sand. The rotation limits the damage,
because a slower plasma has a smaller \(E_r\) and torque. A measurement of \(E_r\), which follows the rotation, gains more than a better torque model.

## Fusion power of a tokamak at Q = 10

```mermaid
flowchart LR
    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111
    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111
    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111
    density["density<br/>own 5 %, total 5 %"]:::firm
    heating["external heating<br/>own 5 %, total 5 %"]:::firm
    scaling["confinement scaling<br/>own 20 %, total 20 %"]:::fair
    power["heating power<br/>own 1 %, total factor 1.6"]:::sand
    energy["stored energy<br/>own 1 %, total factor 1.4"]:::fair
    fusion["fusion power<br/>own 5 %, total factor 2.0"]:::sand
    heating -->|"0.33"| power
    fusion -->|"0.67"| power
    scaling -->|"1.00"| energy
    density -->|"0.41"| energy
    power -->|"0.31"| energy
    energy -->|"2.00"| fusion
```

Largest gains for fusion power, from factor 2.0

| One step alone | error after it |
|---|---|
| measure stored energy to 5 %, 1.1 M€, 18 months | 11 % |
| better model: confinement scaling to 5 % | 21 % |

The scatter of 20 % of the confinement scaling becomes a factor of 2, because the fusion power heats the plasma.

## Island in a stellarator with bootstrap current

```mermaid
flowchart LR
    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111
    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111
    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111
    coil["resonant field of the coils<br/>own 20 %, total 20 %"]:::fair
    pressure["pressure<br/>own 20 %, total 20 %"]:::fair
    bootstrap["bootstrap current<br/>own 20 %, total 28 %"]:::fair
    iota["rotational transform<br/>own 1 %, total 6 %"]:::firm
    vacuum["coil field at the resonance<br/>own 1 %, total factor 3.2"]:::sand
    layer["shielding in the layer<br/>own factor 10.0, total factor 10.0"]:::sand
    flux["reconnected flux<br/>own 1 %, total factor 13.2"]:::sand
    width["island width<br/>own 1 %, total factor 3.6"]:::sand
    pressure -->|"1.00"| bootstrap
    bootstrap -->|"0.20"| iota
    coil -->|"1.00"| vacuum
    iota -->|"-20.00"| vacuum
    vacuum -->|"1.00"| flux
    layer -->|"1.00"| flux
    flux -->|"0.50"| width
```

Largest gains for island width, from factor 3.6

| One step alone | error after it |
|---|---|
| better model: shielding in the layer to factor 2.0 | factor 2.0 |
| measure bootstrap current to 5 % | factor 3.2 |

At low shear the bootstrap current moves the resonance so far that the field there changes by a factor of 3. The unknown shielding
adds more. The [range of the reconnected flux](resonance-range.md) replaces its class by limits.

## Anomalous transport and the choice of models

Best chains of models for temperature

| Cost | Models | error | best measurement | error with it |
|---|---|---|---|---|
|  1.E-02 | typical diffusivity, 1/nu formula | factor 1.6 | density | factor 1.6 |
|  2.E-02 | regression with gyro-Bohm constraint, 1/nu formula | 24 % | density | 23 % |
|  1.E+00 | quasilinear flux, 1/nu formula | 22 % | density | 21 % |
|  1.E+06 | nonlinear gyrokinetics, 1/nu formula | 10 % | density | 8 % |

Costs in core seconds per evaluation, orders of magnitude. A steep diffusivity damps the error: a factor of 2 in it is
24 % in the temperature. A better neoclassical model does not appear, since turbulence carries 90 % of the heat.
