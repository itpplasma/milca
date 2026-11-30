# Gallery demo models

Models and error conventions of the lecture demos. Status labels (certified,
certified-discrete, reference comparison, indicator, statistical, candidate)
are defined in
[quantum-microscopic-validation.md](quantum-microscopic-validation.md#status-vocabulary).
Each demo's own document states its model, oracles and derivative scope.

## Reduced models

The bounded-velocity distribution in the moments example is specified by its
finite Fourier/P1 coefficients. It differs from an unbounded
Maxwellian-plus-beam profile, and no omitted velocity tail enters its
certificate.

The shielding relaxation solves, in normalized units,

\[
\partial_t\eta=\partial_x^2\eta-\eta+\rho_{\rm ext},
\qquad -\partial_x^2\phi=\rho_{\rm ext}-\eta.
\]

Here \(\eta\) is the electron-density excess. The periodic source has zero
mean and a finite supplied Fourier expansion. This is an overdamped,
linearized mobility model with electrostatic feedback. It is distinct from
collisionless Vlasov dynamics and from the microscopic shielding demo, whose
screening emerges from Coulomb trajectories. Its steady state is the linear
Debye equilibrium.

The oscillating slab uses \(\tau=\omega_{pe}t\) and displacement normalized
by its initial amplitude, with reference solution \(\cos\tau\). Its restoring
field follows from planar charge separation. A uniform shift of particles in a
fully periodic homogeneous three-dimensional plasma has different boundary
conditions, so the periodic OCP demo uses a finite-k displacement instead. The
slab derivation is given in
[Fitzpatrick's plasma-frequency lecture](https://farside.ph.utexas.edu/teaching/plasma/lectures1/node6.html).

The pair quench ([quantum-reference-gallery.md](quantum-reference-gallery.md),
[classical-pair.md](classical-pair.md)) is a microscopic cold-quench example,
not a hot bulk-degeneracy or Debye-screening simulation. Its quantum bands
cover the declared finite basis, and its classical intervals describe sampling
uncertainty.

## Error and derivative interpretation

Connected bands include the declared reconstruction error and a margin over
the entire displayed segment. They are deterministic numerical enclosures
for the named reduced model. They do not bound a different physical model,
statistical fluctuations or a model-reduction remainder. Statistical bands in
the microscopic demos state their sampling law.

The particle Dirac measure has no pointwise distribution band. Particle
moments are weak observables with their own quadrature status. Density and
bulk velocity from the Eulerian distribution have separate bounds, and
division requires a strictly positive enclosed density.

Smooth mathematical leaves have generated primal/JVP/VJP families.
Discrete loading choices, contact events, spin sectors and display wrapping
have explicit derivative domains. A generated derivative is not a certified
continuous sensitivity.
