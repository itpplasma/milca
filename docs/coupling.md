# Background, drive and induced response

Fields decompose as

    B = B0 + delta B_ext + delta B_plasma,

and likewise for E. The background B0 contains its declared plasma and
external components, and the drive delta B_ext and induced response
delta B_plasma must not count them again. Each component is prescribed,
solved, enclosed or time-varying. An external electric or magnetic drive
satisfies the chosen Maxwell and boundary relations, including induction.
Background evolution and induced feedback are independent choices, subject to
model consistency.

| Background | Drive | Induced response | Problem |
|---|---|---|---|
| Fixed | Prescribed | None | Test-field experiment |
| Fixed | Prescribed | Self-consistent | Forced linear or stated perturbative response |
| Fixed | None | Self-consistent | Eigenmode or stability problem with frequency and normalization |
| Evolving | Optional external | Self-consistent | Nonlinear trajectory |
| Solved simultaneously | Optional external | Self-consistent | Coupled steady equilibrium or state |

In a resonant magnetic perturbation (RMP) case the orbit sees
delta B_ext + delta B_plasma when the model includes both. Freezing B0 and the
bulk profiles does not remove the self-consistent perturbation solve.
Linearization gives the constrained operator

    L[U0] delta U = S_ext,

with the background residual and its uncertainty accounted for. This is a
different problem from the full nonlinear equilibrium.

## Population roles

Representation (full-kinetic FK, gyrokinetic GK, drift-kinetic DK, fluid,
bulk) is separate from the coupling role. A solved FK minority can be passive
and a reduced DK population can back-react. Each population declares whether
it is evolved (`evolve`), contributes charge, current or pressure to the fields
(`sources_fields`) and feels the induced response (`feels_response`). These
flags do not define a physical model by themselves:

- An algebraic adiabatic population responds and sources fields without an
  evolution equation.
- Collisional and reaction momentum and energy feedback is declared separately.
- A frozen distribution that feels fields needs an explicit prescribed
  functional response, otherwise the response is only a diagnostic
  interpretation.
- Fixed sources contribute prescribed charge and current without an evolved
  distribution.

| Population | Semantics | Required balance |
|---|---|---|
| Active kinetic | Solved, sources response, feels response | Coupled charge, energy and momentum |
| Test kinetic | Solved, no back-reaction, feels selected fields | One-way energy exchange with an external reservoir |
| Fixed reservoir | Not evolved, prescribed sources or collision background | Declared continuity and reservoir transfer |
| Algebraic closure | Instantaneous selected response | Consistent field and closure action |

For thermal MHD with energetic kinetic species, the model declares which
populations the bulk counts and whether the kinetic response feeds back.
Collisions, atomic reactions and surfaces follow the same source and exchange
accounting. A passive diagnostic population does not source the fields and
has no closed-system total-energy certificate.

A problem is specified by background, drive, induced response, population
roles, field equations, constraints and observable pullbacks. Its certificate
names the partially or fully self-consistent mathematical problem actually
solved.
