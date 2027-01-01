---
title: Quantities, models, codes and evidence
ordered_subpage: core.md
                 sources.md
                 mhd.md
                 neoclassical.md
                 transport.md
                 confinement.md
                 edge.md
                 codes.md
                 models.md
                 verification.md
                 confidence.md
                 plasmas.md
                 literature.md
---

Which quantity depends on which, with what exponent, from which model and code, with what evidence and error. The program
`plasma_chain` turns any selection of these relations, measurements and assumptions into expected values with error bands.

## Seven views of the same tables

| View | Arrow or row | Page |
|---|---|---|
| model hierarchy | a model derived from another under an assumption | [graph of plasma models](../model-graph.html) |
| quantities | a quantity that depends on another with an exponent | [shared](core.html), [small and starting plasmas](plasmas.html), [plant](sources.html), [equilibrium and stability](mhd.html), [collisional transport](neoclassical.html), [turbulence and confinement](transport.html), [edge and limits](edge.html) |
| confinement laws | a published law with its data, regime and definitions | [laws](confinement.html) |
| codes | a code that solves a model and delivers a quantity | [codes](codes.html) |
| confidence | why a model is used, what limits it, which inputs are adjusted | [models](models.html), [grades and sources](https://github.com/itpplasma/milca/blob/main/docs/model-confidence.md) |
| checks | two models that agree in their common range, with the difference found | [models that check each other](verification.html) |
| discharge | the state of limits, models, codes and measurements for each model on the way from launched power to loads, gaps first | [evidence](confidence.html) |
| literature | a published result for or against a relation, and its quality | [results](literature.html) |

The pages are written by `plasma_tables` from the tables in [`knowledge/`](https://github.com/itpplasma/milca/blob/main/knowledge/FORMAT.md).

## Chain

Each quantity \(x_i\) has one origin: an input with its error, a relation \(f_i\), or the usual range of present and planned
devices if nothing better is known. With logarithms and the error \(e_i\) of the relation or input,

$$
\ln x_i=\ln f_i(x_1,x_2,\dots)+e_i. \tag{1}
$$

Newton's method solves (1) including loops, such as fusion heating that raises the temperature. Samples of \(e\) give samples
of \(x\), whose median and 68 % band are printed. Large errors need no linearisation.

**States without or with several solutions.** The program prints the share of samples in which a difference, such as a net torque
or a heating power less radiation, would have to be negative. The bands hold for the other samples. A second warning gives the
share of samples with another steady state, such as a cold and a burning plasma. The group `state_near` selects one.

**Measurements** \(y_k\) with error \(\sigma_k\) weight each sample with its likelihood (Bayes' rule),

$$
w\propto\exp\Big[-\sum_k\frac{(\ln x_k-\ln y_k)^2}{2\sigma_k^2}\Big]. \tag{2}
$$

They correct every quantity that shares errors with the measured one. The program prints how many samples carry the result.
For a device that does not exist it refuses measurements and names the test on existing devices instead.

**Extrapolation.** Relations carry the range in which they were tested. At a distance of \(d\) half widths outside of this range,
in logarithms, the error grows to \((1+d)\) times its value inside. This rule is an assumption.

A law of confinement also names its regime, such as H-mode. The program warns if `regime` in the group `case` differs or is missing.

**Common causes.** Errors of relations with the same cause, such as two torques from one uncertain field, share half of their
variance. This share is an assumption too.

**Accuracy.** Class A to E stands for a standard deviation of 1 %, 5 %, 20 %, a factor of 2 and of 10. Relations with unknown error
count as E and are named in the output.

## Causes and correlations

Prediction for a discharge like those in a database needs a correlation. The design of a device changes some inputs alone and needs
causes. Every relation is therefore marked:

| Mark | Meaning | Example |
|---|---|---|
| definition | true by its meaning | \(\beta=2\mu_0p/B^2\) |
| constraint | holds without a direction, what is controlled decides | force balance |
| causal | changing the source changes the target | torque of a field perturbation |
| correlation | seen together, the cause may be a third quantity or the selection of the data | density and current in confinement databases |

Beams that give heat and momentum, or the selection of successful discharges, create correlations without a cause. A scan that
changes one actuator alone separates them, and such scans are marked `intervention` in the literature table.

## Quality of evidence

| Strongest to weakest | |
|---|---|
| prediction of data left out, or of another device, with full error bars | independent test |
| Bayesian comparison of models | depends on the assumed prior ranges |
| \(\chi^2\) with full error bars | tests one model |
| significance | with thousands of points nearly every effect is significant, also a small or wrong one |
| agreement in a plot without error bars | trend |
| agreement after inputs were adjusted | fit, no test |

Results that use the same data count once. Failures are published less often than successes.

## Use

```
plasma_chain examples/plasma-chain/CASE.nml
```

| Group in the input | Content |
|---|---|
| `case` | title, `configuration` (tokamak or stellarator), `plasma` (`large`, `small` or `startup`, [usual ranges](plasmas.html)), `exists`, `targets` |
| `given_value` | name, `value` with relative `error`, or `lower` and `upper` for four standard deviations, `basis` = design, measured or assumed |
| `choose` | a relation instead of the default one, with `error` if the error for this device is known |
| `correlated` | `names` of two given values and the correlation `value` of their errors |
| `state_near` | name and `value` of a quantity near the wanted one of several steady states |

The output holds the values with bands, the weak points, the largest sources of error with the step that reduces them, and the graph of
the chain. Computed errors of a finished calculation replace the classes as `given_value`.
