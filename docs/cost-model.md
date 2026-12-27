# Cost of models, codes and evidence

The model gives the cost of a better model or of evidence for it, and by how much the error of a prediction then shrinks. It
extends the [error budget](model-budget.md) by a price. The values hold for December 2026, as medians with ranges from 5 % to 95 %.

## Cost of a step

A step needs \(d_k\) person days of work \(k\) (code, analysis, checking) without AI. AI shortens the work by the factor \(a_k\). With
the price \(w\) of a person day and \(t\) of the tokens used on it, \(n\) runs of \(u\) hours at the price \(p\) per hour, and money
\(M\) for machine time or hardware

$$
C=(w+t)\sum_k\frac{d_k}{a_k}+n\,u\,p+M. \tag{1}
$$

Without AI \(a_k=1\) and \(t=0\). With \(N_p\) people working 20 days a month and the waiting time \(T_w\) for machine, access or
building, shortened by \(a_w\), the step takes the months

$$
T=\frac1{20\,N_p}\sum_k\frac{d_k}{a_k}+\frac{T_w}{a_w}. \tag{2}
$$

## Cost of a run

A speedup \(S\) is reached once with \(d_S\) person days and shared by \(m\) campaigns of \(n\) runs,

$$
c=\frac{u\,p}S+\frac{(w+t)\,d_S}{m\,n},\qquad S=S_\text{code}\,S_\text{GPU}\,S_\text{algorithm}. \tag{3}
$$

Each factor has a chance of success, and a failed one counts as 1. \(S_\text{GPU}\) compares hardware of equal price, not one card
with one core.

## Gain of a step

Relation \(i\) with the standard error \(\sigma_i\) has the share \(s_i\) of the variance \(V\) of the logarithm of the predicted quantity.
A new model with the error \(\sigma\) replaces it only where it is better,

$$
\frac{V'}V=1-\sum_i s_i\Bigl[1-\min\Bigl(1,\frac{\sigma^2}{\sigma_i^2}\Bigr)\Bigr],\qquad G=q\,\bigl(1-\sqrt{V'/V}\bigr), \tag{4}
$$

where \(q\) is the chance of success and \(G\) the relative narrowing of the band. The error of the new model depends on its evidence,

$$
\sigma=\begin{cases}\sigma_0&\text{without a test against measurements}\\ \sigma_1\sqrt{1+1/N}&\text{after a test on }N\text{ independent cases with the scatter }\sigma_1.\end{cases} \tag{5}
$$

\(\sigma_0\) is the root mean square of \(|\ln(\text{measured}/\text{calculated})|\) in the first tests of models of the same kind.
Agreement between codes leaves it unchanged.

## Values

| Table in [`knowledge/costs`](https://github.com/itpplasma/milca/tree/main/knowledge/costs) | Content |
|---|---|
| `compute.csv` | cost of published runs in core or GPU hours |
| `speedup.csv` | 67 codes: present state, run cost, possible gain by better code, GPU and algorithm, use of the gain |
| `speedup_evidence.csv` | measured speedups behind these estimates |
| `prices.csv` | core and GPU hours, electricity, person and experiment days |
| `ai_factors.csv` | factors \(a_k\) |
| `evidence_cost.csv` | work, money and time of ten kinds of evidence, and what each does not show |
| `first_tests.csv` | first comparisons of models with measurements, for \(\sigma_0\) |
| `evidence_counts.csv` | relations of the [quantity map](../doc/user/quantities/index.md) by test |
| `sources.csv` | sources by key. `recall` marks a value without a source |

- 42 of the 67 run costs and most possible speedups are estimates or analogies, named in the column of their basis. They are no
  statement of the authors of these codes.
- The factors \(a_k\) lie between published measurements and assumptions. Their ranges span a factor of up to 10.
- Published tests favour agreement, so \(\sigma_0\) is too small.

Rankings of steps, costs of whole chains and their sensitivity are results of the [prediction
project](prediction-roadmap.md#repositories).
