# Graph of plasma models

An arrow runs from a parent model to a model derived from it. The ladder runs
from speculative unified theories at the top to trivial models at the bottom,
and every rung is checked against its parent in their common range of
validity. The derivations behind the arrows are in the
[theory map](theory-map.md), the implementation of every rung in the
[model ladder plan](model-ladder-plan.md).

```mermaid
flowchart TB
    classDef spec fill:#ffffff,stroke:#999999,stroke-width:2px,stroke-dasharray:2 4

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
    AN --> ZD
    FK --> TEQ
    QF --> TEQ
    TEQ --> FORM
    COLL --> FORM
    ZD --> DIM
    FORM --> DIM
    DIM --> TRIV
    TEQ --> TRIV
```

Dotted grey: speculative theory without experimental confirmation, used only
through tractable limits. A dotted arrow supplies rates, sources or an
alternative field equation to a model instead of deriving it.

| Model | Page |
|---|---|
| relativistic many-particle system | [microscopic many-body](microscopic-many-body.md) |
| classical pairs, Coulomb encounters | [classical pair](classical-pair.md), [Coulomb encounter](coulomb-encounter.md) |
| one-component plasma, Debye sphere | [OCP](ocp-microscopic.md), [Debye sphere](debye-sphere.md) |
| BBGKY, correlation hierarchy | [correlation hierarchy](correlation-hierarchy.md) |
| finite-basis fermions, jellium, Hartree-Fock, Fermi gas | [quantum Fock](quantum-fock.md), [jellium](jellium-cell.md), [mean field](mean-field-cell.md), [Fermi gas](fermi-gas.md) |
| Wigner, quantum kinetics | [screening and Wigner](screening-wigner.md), [quantum plasma](quantum-plasma.md) |
| Vlasov-Maxwell-Fokker-Planck | [first example](first-example.md), [steady laboratory](steady-laboratory.md) |
| collision operators | [collisions](collisions.md) |
| gyrokinetic | [model family](model-family.md) |
| drift kinetic, bounce-averaged, neoclassical | [drift kinetics](drift-kinetics.md), [extensions](drift-kinetics-extensions.md) |
| gyrofluid, gyromoments, Landau fluid | [moment models](moment-models.md) |
| multi-fluid, Hall, extended MHD | [model family](model-family.md) |
| visco-resistive MHD | [nonlinear resistive MHD](nonlinear-resistive-mhd.md), [section](vrmhd-section.md) |
| linear MHD response, ideal energy | [linear response](mhd-linear-response.md), [ideal energy](ideal-xi.md) |
| axisymmetric equilibria | [Grad-Shafranov](grad-shafranov.md), [free boundary](gs-free-boundary.md), [inverse](gs-inverse.md) |
| 3D equilibria | [ideal maps](ideal-map-3d.md), [non-nested](equilibrium-nonnested.md), [Taylor](equilibrium-beltrami.md) |
| edge | [edge physics](edge-physics.md) |
| reacting plasmas, radiation | [reacting](reacting-partially-ionized.md), [radiation](radiation.md) |
| macro transport | [transport and multiscale](transport-multiscale.md) |
| QED in a box, QED kinetics, radiation collisions | [QED and radiation](qed-radiation.md) |
| nuclear reactions | [nuclear reactions](nuclear-reactions.md), [pp fusion](pp-fusion.md) |
| general relativity, post-Newtonian, self-gravitating many-body, dark matter, modified gravity | [gravity](gravity.md) |
| unified theories, grand unification, beyond the Standard Model | [model ladder plan](model-ladder-plan.md#speculative-top) |
| semiclassical gravity, Standard Model, electroweak, QCD, quark-gluon plasma, thermal field theory | [model ladder plan](model-ladder-plan.md#fundamental-top) |
| reduced profile transport, surrogates, analytic limits, circuit models, 0-D balance | [model ladder plan](model-ladder-plan.md#reduced-bottom) |
| thermodynamic equilibrium, formulary, dimensional analysis, triviality | [model ladder plan](model-ladder-plan.md#trivial-bottom) |
