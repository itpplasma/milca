# Isolated Coulomb cloud

The cloud is an uncertified illustration, not a periodic Debye-shielding
benchmark. It evolves 32 mutually interacting particles in three positions and
three velocities. Every electron has normalized mass 1 and charge -1, and the
Coulomb prefactor is 1. There are no particle weights and no screened pair
potentials.

A fixed, uniformly charged positive sphere has radius 3 and total charge 32. Its
force follows Gauss' law inside and outside the sphere, and its surface is not a
reflecting wall. Two runs start from the same deterministic positions and
velocities, a nonthermal Fibonacci shell at radius 2.5 with velocity components
of amplitude 0.4. The second run adds a fixed negative point impurity with
electron-impurity coupling 2, so the isolated system need not be neutral. There
is no minimum-image approximation, cutoff, thermostat, effective collision
operator, radiation reaction or self force. Mutual electrostatic forces are
instantaneous, the nonrelativistic Coulomb limit of Maxwell-Lorentz dynamics.

The radial empirical CDF uses the 3D radii. It is neither a continuum pointwise
density nor a statistical confidence statement. A nonthermal, small-N confined
cloud does not establish an equilibrium screening length, a Vlasov limit or
tokamak collisionality. Those require the periodic, weak-coupling and
ensemble/size/box gates of [the microscopic plan](microscopic-many-body.md).

## Generated leaves and integrator

FortSym emits the Coulomb force and potential with primal/JVP/VJP, the
background, subflows and observable leaves. The Gauss field is continuous at the
sphere surface, while its spatial derivative jumps there. The norm and
point-force derivative require nonzero separation. Unresolved pair or impurity
encounters fail instead of being softened. Force-leaf derivatives use Euclidean
pairings, and there are no trajectory derivatives.

FortNum's Strang kick/drift composition advances the state with step 0.001 over
normalized time 0 to 12. The energy curve is a Hamiltonian conservation
diagnostic, not a trajectory enclosure. Numerical trajectory, model-reduction
and statistical bounds are unavailable, and no band is derived from the energy
defect or a step-refinement difference.

## Tests

Registered tests check independent Gauss-law and potential oracles, Coulomb
action-reaction, an exact single-electron harmonic orbit, an independently
derived background directional derivative and the JVP/VJP pairing identity.
They do not certify a 32-electron trajectory.
