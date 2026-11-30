# Reacting and partially ionized plasma models

Fusion edge, industrial and low-temperature, atmospheric and planetary plasmas
share one species, reaction and transport framework. Weakly and partially
ionized plasmas are configurations in which charged species, neutral gas,
internal states, reactions, fields and surfaces have comparable importance.

The reusable state may contain

\[
\{f_e,f_i,f_n\},
\quad
\{n_a,\mathbf u_a,T_a\},
\quad
\text{internal-state populations},
\quad
E,B,
\quad
\text{surface state}.
\]

Each population chooses the cheapest adequate closure.

## Electron hierarchy

Low-temperature electron kinetics uses the reduced path

\[
\text{local-field/tabulated mobility/rates}
\rightarrow
\text{electron-energy equation}
\rightarrow
\text{two-/multi-term Boltzmann EEDF}
\rightarrow
\text{full kinetic electrons}.
\]

Reaction and transport coefficients are functionals of the declared EEDF, not
automatically Maxwellian functions of one temperature.

For a reaction \(r\),

\[
K_r[f_e]
=
\int f_e(\mathbf v)\,\sigma_r(E)\,v\,d^3v
\]

or the corresponding reduced-energy/angular form. The reduced Boltzmann and FK
paths use the same cross-section data.

## Heavy-particle/neutral hierarchy

Heavy particles span

\[
\text{prescribed background}
\rightarrow
\text{reaction-diffusion}
\rightarrow
\text{multi-temperature/multispecies fluid}
\rightarrow
\text{compressible Navier--Stokes}
\rightarrow
\text{rarefied kinetic/DSMC-like}.
\]

The charged-neutral exchange operator accounts for mass, momentum, energy,
charge exchange and reactions. A fluid neutral model and a kinetic neutral model
are two representations of named physical closures, not separate application
codes.

## Internal states and chemistry

Sparse reaction networks may include atoms, ions, molecules, negative ions,
metastables and vibrational/rotational/electronic states.

Reductions are

- explicit state-to-state kinetics
- grouped levels
- collisional-radiative quasi-steady closures
- effective vibrational/rotational temperatures
- LTE where justified

Reaction records carry thresholds, internal energies, product distributions,
units, validity ranges and source provenance.

Large networks use FortSym-generated sparse residual/JVP/VJP evaluation, and
generic sparse linear algebra belongs upstream.

## Drift-diffusion and ionization fronts

The charged-fluid branch has the form

\[
\partial_t n_s+\nabla\cdot
\left(n_s\mathbf u_s
-\mathbf D_s\nabla n_s\right)
=S_s,
\]

with mobility/drift supplied by the selected field/transport closure and
Poisson/Maxwell coupling.

With reaction and photon source terms it describes ionization fronts and
streamer-like problems. Front resolution requires AMR or an equivalent
adaptive, front-capable spatial method rather than a uniform fine mesh.
Photoionization is a nonlocal reduced source or uses the common radiation
transport hierarchy.

## Partial-ionization electrodynamics

Reduced one- and multi-fluid models may include, when derived for the selected
regime,

- ion-neutral friction
- ambipolar diffusion
- Hall/Pedersen conductivity
- anisotropic resistivity
- neutral-wind/electrodynamic coupling

These are closures of the common species equations. They do not replace the
kinetic charged/neutral path and must expose their reduction assumptions.

## Multi-temperature thermodynamics

The state may distinguish electron, ion, neutral and internal-mode
temperatures, for example

\[
T_e,\quad T_i,\quad T_n,\quad T_{\rm vib},\quad T_{\rm rot}.
\]

Energy exchange between them is explicit. One-temperature LTE is a selectable
limit, not a universal assumption.

EOS, transport and reaction data may come from external tables with hashes,
units and uncertainty metadata.

## Electrodes, dielectrics and surfaces

The common surface operator covers

- conducting/floating electrodes
- dielectric permittivity and conductivity
- evolving surface charge
- secondary-electron emission
- thermionic, field and photo-emission
- adsorption/desorption and surface reaction coverages
- sputtering, deposition and etching yields

A dielectric surface may evolve

\[
\partial_t \sigma_s
=
J^{\rm plasma}_n-J^{\rm material}_n
\]

with the field boundary condition using the same surface charge.

Incoming energy-angle-resolved fluxes are passed to surface chemistry through a
generic interface. Detailed solid chemistry and morphology are external
providers.

## Adjacent-media coupling

Plasma-liquid or detailed material applications use a conservative interface
port rather than importing an entire liquid/solid solver into MILCA.

The interface exchanges declared particle/species fluxes, current, heat,
potential and reaction products. External media return boundary state and
fluxes with their own numerical/model uncertainty.

## Validation ladder

1. homogeneous reaction network with exact equilibrium and relaxation
2. electron swarm or reduced-Boltzmann coefficient benchmark
3. 1D drift-diffusion/Poisson front
4. dielectric surface charging
5. neutral-flow/reaction coupling
6. kinetic-electron versus reduced-EEDF comparison
7. cross-domain physical case

Application-specific databases and geometries enter after these primitives
work.
