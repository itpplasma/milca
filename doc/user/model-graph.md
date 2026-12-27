---
title: Graph of plasma models
---

An arrow runs from a parent model to a model derived from it. The ladder runs
from speculative unified theories at the top to trivial models at the bottom,
and every rung is checked against its parent in their common range of
validity. The derivations behind the arrows are in the
[theory map](https://github.com/itpplasma/milca/blob/main/docs/theory-map.md), the implementation of every rung in the
[model ladder plan](https://github.com/itpplasma/milca/blob/main/docs/model-ladder-plan.md).

```mermaid
flowchart TB
    classDef spec fill:#ffffff,stroke:#999999,stroke-width:2px,stroke-dasharray:2 4

    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef high fill:#cfe8d5,stroke:#2e7d4f,color:#111111
    classDef medium fill:#fbeec2,stroke:#a67c00,color:#111111
    classDef low fill:#f6cfc4,stroke:#b5452c,color:#111111

    TOE["unified theories (speculative): strings and M-theory,<br/>loop quantum gravity, asymptotic safety, causal sets"]:::spec
    GUT["grand unification and beyond the Standard Model<br/>(speculative): SU(5), SO(10), supersymmetry, axions"]:::spec
    QGR["semiclassical gravity: quantum fields in curved<br/>spacetime, Hawking radiation, Schwinger pairs"]
    SM["Standard Model: electroweak theory and QCD"]
    EW["electroweak: weak rates, neutrino transport"]
    QCD["QCD: lattice, chiral effective field theory"]
    QGP["quark-gluon plasma: hard thermal loops,<br/>QCD kinetics, viscous hydrodynamics"]
    TFT["thermal field theory: finite-temperature QED,<br/>screening, damping, equation of state"]

    NB["relativistic Maxwell-Lorentz<br/>many-particle system"]
    CL["classical pairs, Coulomb encounters,<br/>one-component plasma, Debye sphere"]
    BBGKY["BBGKY, correlation hierarchy"]
    QM["many-electron quantum mechanics"]
    QF["finite-basis fermions, jellium,<br/>Hartree-Fock, Fermi gas"]
    QW["Wigner, quantum kinetics"]
    FK["Vlasov-Maxwell-Fokker-Planck"]
    LAB["1X1V Vlasov-Poisson-<br/>Fokker-Planck laboratory"]
    COLL["Landau, Rosenbluth,<br/>linearised collision operators"]
    GK["gyrokinetic"]
    DK["drift kinetic: thin and<br/>finite orbit width"]
    BA["bounce-averaged, resonant"]
    NEO["neoclassical transport:<br/>NTV, bootstrap, E_r"]
    GF["gyrofluid, gyromoments,<br/>Landau fluid"]
    MF["multi-fluid, Hall, extended MHD"]
    MHD["visco-resistive MHD,<br/>3D and helical 2D"]
    LIN["linear MHD response,<br/>ideal energy"]
    EQ2["axisymmetric equilibria:<br/>Grad-Shafranov, free boundary, inverse"]
    EQ3["3D equilibria: frozen-in maps,<br/>non-nested, islands, Taylor"]
    EDGE["edge: sheath fluid, neutrals,<br/>full-f drift kinetics"]
    RX["reacting, partially ionised,<br/>radiation"]
    TR["macro transport, multiscale coupling"]
    QED["QED in a box: electrons, positrons,<br/>photons in Fock space"]
    QKIN["QED kinetics: Boltzmann for electrons,<br/>positrons, photons; tree-level cross sections"]
    RADC["radiation reaction, radiation collision<br/>operator, pair balance"]
    NUC["nuclear reactions: few-body, potential, R-matrix,<br/>S factors, rate kernels, nuclear elastic scattering"]
    GR["general relativity: 3+1, GRMHD,<br/>cosmological background"]
    PN["post-Newtonian many-body"]
    GRAV["self-gravitating many-body:<br/>stars, clusters, dark matter"]
    GVP["Vlasov-Poisson gravity, fuzzy dark matter,<br/>self-interacting dark matter"]
    MOND["modified gravity: QUMOND, AQUAL<br/>(alternative to dark matter)"]
    GFL["self-gravitating fluids with cooling"]
    RPT["reduced profile transport: 1.5D,<br/>critical gradient, stiff models"]
    SUR["surrogates: neural networks and tables<br/>trained on the rungs above"]
    EMP["regressions over many devices: scaling laws<br/>with similarity constraint, profiles"]
    AN["analytic equilibria and limits: Solov'ev, Shafranov shift,<br/>Troyon, Greenwald, Mercier, Suydam"]
    CIR["circuit and filament models:<br/>plasma current, vertical stability"]
    ZD["0-D balance: power and particles, confinement<br/>scaling, Lawson, POPCON, systems model"]
    TEQ["thermodynamic equilibrium: Maxwellian,<br/>Saha, Boltzmann, Planck"]
    FORM["formulary: Debye length, gyroradius,<br/>collision times, plasma parameter"]
    DIM["dimensional analysis: dimensionless numbers,<br/>similarity, order of magnitude"]
    TRIV["triviality: vacuum, uniform plasma at rest,<br/>quasineutrality, ideal gas p = n T"]

    TOE -.-> GUT
    TOE -.-> QGR
    GUT -.-> SM
    QGR --> GR
    QGR --> QED
    SM --> EW
    SM --> QCD
    EW --> QED
    EW -.-> NUC
    QCD --> NUC
    QCD --> QGP
    TFT --> QGP
    QED --> TFT
    TFT --> QKIN
    QED --> NB
    QED --> QM
    QED --> QKIN
    QKIN --> COLL
    QKIN --> RADC
    RADC --> FK
    RADC --> RX
    NUC -.-> FK
    NUC -.-> RX
    GR --> PN
    GR --> MHD
    PN --> GRAV
    GRAV --> GVP
    QW --> GVP
    GVP --> GFL
    RADC -.-> GFL
    MOND -.-> GVP
    NB --> CL
    NB --> BBGKY
    QM --> QF
    QM --> QW
    QW --> FK
    BBGKY --> FK
    BBGKY --> COLL
    FK --> LAB
    FK --> GK
    FK --> GF
    COLL --> DK
    GK --> DK
    DK --> BA
    DK --> NEO
    BA --> NEO
    GF --> MF
    MF --> MHD
    MHD --> LIN
    MHD --> EQ2
    MHD --> EQ3
    MF --> EDGE
    DK --> EDGE
    MF --> RX
    NEO --> TR
    MHD --> TR
    TR --> RPT
    GK -.-> SUR
    NEO -.-> SUR
    TR -.-> SUR
    SUR -.-> RPT
    EQ2 --> AN
    LIN --> AN
    EQ2 --> CIR
    RPT --> ZD
    CIR --> ZD
    EMP -.-> ZD
    EMP -.-> RPT
    AN --> ZD
    FK --> TEQ
    QF --> TEQ
    TEQ --> FORM
    COLL --> FORM
    ZD --> DIM
    FORM --> DIM
    DIM --> TRIV
    TEQ --> TRIV

    class QCD,QED,NUC,GR,PN,COLL,LIN high
    class QGP,MOND,GK,NEO,GF,MF,MHD,EQ2,TR,RPT,SUR,EMP,AN,ZD medium
    class BA,EQ3,EDGE low
```

Colour: confidence that the model describes experiments, green high, yellow medium, red low, white open or without
measurement. A box with several models has the colour of the weakest one that is graded. Exceptions, grades and
sources are in [confidence in the physics models](https://github.com/itpplasma/milca/blob/main/docs/model-confidence.md).

Dotted grey: speculative theory without experimental confirmation, used only
through tractable limits. A dotted arrow supplies rates, sources or an
alternative field equation to a model instead of deriving it.

| Model | Page |
|---|---|
| relativistic many-particle system | [microscopic many-body](https://github.com/itpplasma/milca/blob/main/docs/microscopic-many-body.md) |
| classical pairs, Coulomb encounters | [classical pair](https://github.com/itpplasma/milca/blob/main/docs/classical-pair.md), [Coulomb encounter](https://github.com/itpplasma/milca/blob/main/docs/coulomb-encounter.md) |
| one-component plasma, Debye sphere | [OCP](https://github.com/itpplasma/milca/blob/main/docs/ocp-microscopic.md), [Debye sphere](https://github.com/itpplasma/milca/blob/main/docs/debye-sphere.md) |
| BBGKY, correlation hierarchy | [correlation hierarchy](https://github.com/itpplasma/milca/blob/main/docs/correlation-hierarchy.md) |
| finite-basis fermions, jellium, Hartree-Fock, Fermi gas | [quantum Fock](https://github.com/itpplasma/milca/blob/main/docs/quantum-fock.md), [jellium](https://github.com/itpplasma/milca/blob/main/docs/jellium-cell.md), [mean field](https://github.com/itpplasma/milca/blob/main/docs/mean-field-cell.md), [Fermi gas](https://github.com/itpplasma/milca/blob/main/docs/fermi-gas.md) |
| Wigner, quantum kinetics | [screening and Wigner](https://github.com/itpplasma/milca/blob/main/docs/screening-wigner.md), [quantum plasma](https://github.com/itpplasma/milca/blob/main/docs/quantum-plasma.md) |
| Vlasov-Maxwell-Fokker-Planck | [first example](https://github.com/itpplasma/milca/blob/main/docs/first-example.md), [steady laboratory](https://github.com/itpplasma/milca/blob/main/docs/steady-laboratory.md) |
| collision operators | [collisions](https://github.com/itpplasma/milca/blob/main/docs/collisions.md) |
| gyrokinetic | [model family](https://github.com/itpplasma/milca/blob/main/docs/model-family.md) |
| drift kinetic, bounce-averaged, neoclassical | [drift kinetics](https://github.com/itpplasma/milca/blob/main/docs/drift-kinetics.md), [extensions](https://github.com/itpplasma/milca/blob/main/docs/drift-kinetics-extensions.md) |
| gyrofluid, gyromoments, Landau fluid | [moment models](https://github.com/itpplasma/milca/blob/main/docs/moment-models.md) |
| multi-fluid, Hall, extended MHD | [model family](https://github.com/itpplasma/milca/blob/main/docs/model-family.md) |
| visco-resistive MHD | [nonlinear resistive MHD](https://github.com/itpplasma/milca/blob/main/docs/nonlinear-resistive-mhd.md), [section](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-section.md) |
| linear MHD response, ideal energy | [linear response](https://github.com/itpplasma/milca/blob/main/docs/mhd-linear-response.md), [ideal energy](https://github.com/itpplasma/milca/blob/main/docs/ideal-xi.md) |
| axisymmetric equilibria | [Grad-Shafranov](https://github.com/itpplasma/milca/blob/main/docs/grad-shafranov.md), [free boundary](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md), [inverse](https://github.com/itpplasma/milca/blob/main/docs/gs-inverse.md) |
| 3D equilibria | [spline-Fourier map](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md), [non-nested](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested.md), [Taylor](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-beltrami.md) |
| edge | [edge physics](https://github.com/itpplasma/milca/blob/main/docs/edge-physics.md) |
| reacting plasmas, radiation | [reacting](https://github.com/itpplasma/milca/blob/main/docs/reacting-partially-ionized.md), [radiation](https://github.com/itpplasma/milca/blob/main/docs/radiation.md) |
| scaling laws, regressions over many devices | [scaling laws](https://github.com/itpplasma/milca/blob/main/docs/scaling-laws.md), [prediction roadmap](https://github.com/itpplasma/milca/blob/main/docs/prediction-roadmap.md) |
| macro transport | [transport and multiscale](https://github.com/itpplasma/milca/blob/main/docs/transport-multiscale.md) |
| QED in a box, QED kinetics, radiation collisions | [QED and radiation](https://github.com/itpplasma/milca/blob/main/docs/qed-radiation.md) |
| nuclear reactions | [nuclear reactions](https://github.com/itpplasma/milca/blob/main/docs/nuclear-reactions.md), [pp fusion](https://github.com/itpplasma/milca/blob/main/docs/pp-fusion.md) |
| general relativity, post-Newtonian, self-gravitating many-body, dark matter, modified gravity | [gravity](https://github.com/itpplasma/milca/blob/main/docs/gravity.md) |
| unified theories, grand unification, beyond the Standard Model | [model ladder plan](https://github.com/itpplasma/milca/blob/main/docs/model-ladder-plan.md#speculative-top) |
| semiclassical gravity, Standard Model, electroweak, QCD, quark-gluon plasma, thermal field theory | [model ladder plan](https://github.com/itpplasma/milca/blob/main/docs/model-ladder-plan.md#fundamental-top) |
| reduced profile transport, surrogates, analytic limits, circuit models, 0-D balance | [model ladder plan](https://github.com/itpplasma/milca/blob/main/docs/model-ladder-plan.md#reduced-bottom) |
| thermodynamic equilibrium, formulary, dimensional analysis, triviality | [model ladder plan](https://github.com/itpplasma/milca/blob/main/docs/model-ladder-plan.md#trivial-bottom) |
