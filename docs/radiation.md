# Radiation hierarchy

The radiation closure is selected by optical depth \(\tau\) and spectral
coupling, not by the application. Radiation exchanges energy, momentum and
sometimes reaction rates with the plasma and with material surfaces, so its
closure enters the same residual and source ledger as collisions, reactions and
fields.

## Fidelity hierarchy

### R0: optically thin local emission and loss

Emissivity and radiated-power models apply when photons escape without
significant reabsorption, as in most magnetic-fusion core and coronal plasmas.
Line and continuum emissivities also serve synthetic diagnostics.

### R1: opacity and escape closures

Frequency- or group-dependent opacity, absorption and escape-factor closures
apply when self-absorption matters but a transport solve does not. They are
physical models with stated geometry assumptions, not numerical corrections.

### R2: grey radiation diffusion

For optically thick plasmas,

\[
\partial_t E_r + \nabla\cdot F_r = S_r,
\qquad
F_r\approx -D_r\nabla E_r,
\]

with a flux limiter only when it is mathematically specified. Matter and
radiation exchange energy conservatively.

### R3: multigroup diffusion and moments

Broad spectral groups \(g\) carry the moments

\[
E_{r,g},\quad F_{r,g},\quad P_{r,g}.
\]

Closures are diffusion, \(P_N\)-type or M1-like, each with verified limits and
the causality and positivity properties of the model.

### R4: angular transport

Where \(\tau\sim1\) and anisotropy matters, discrete-angle, characteristic or
Monte-Carlo photon transport is a further transport representation on the same
mapped geometry, boundaries and stochastic certification.

### R5: non-LTE spectral transfer

Line-by-line, angle- and frequency-dependent transfer with scattering,
frequency redistribution and large non-LTE atomic populations.

## Applicability

At the appropriate rung the hierarchy covers optically thin fusion-core and
coronal losses, edge and divertor line trapping, arcs and thermal plasmas,
atmospheric-entry radiating gas, dense laser, Z-pinch and high-energy-density
plasmas, stellar-interior diffusion and photospheric and chromospheric
problems. The application does not change the radiation state.

## Numerical methods

The numerical families are finite-element or finite-volume diffusion,
implicit stiff matter-radiation energy coupling, multigroup block solves,
moment closures, characteristic or discrete-angle transport and deterministic
or Monte-Carlo photon packets. The
method is chosen independently of the fidelity rung.

## Atomic populations and opacity

Collisional-radiative population kinetics determines emissivity and opacity.
The radiation field in turn changes photoexcitation, photoionization and energy
exchange. The coupling is loose, iterated or monolithic. Atomic and opacity data carry units, provenance, validity ranges and
uncertainty.

## Error decomposition

The total error separates into numerical transport error, group and angular
truncation, opacity and emissivity interpolation, closure error, atomic-data
uncertainty and Monte-Carlo sampling error. A grey or escape-factor model can
be certified numerically without being an exact approximation of a
line-resolved non-LTE plasma.
