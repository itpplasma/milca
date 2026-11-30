# Matched classical two-electron Coulomb quench

The teaching case evolves three-dimensional classical particle pairs, not PIC
macro-particles. It is the classical companion to the
opposite-spin quantum preparation in [quantum-reference-gallery.md](quantum-reference-gallery.md).
It is not a thermodynamic Debye-screening experiment.

Each independent preparation has two equal-mass like charges with
`L=2*pi`, `m=1`, Coulomb coupling `g=2`, and zero initial momenta. The two
positions are independent uniform torus positions. A uniform neutralizing
background removes the zero Fourier mode. Spin is a label in the classical
experiment and does not change its force. The quantum companion starts with
one spin-up and one spin-down particle in the zero-momentum orbitals. Its
initial positive Wigner preparation has the same classical position and
momentum law.

## Periodic interaction and energy ledger

The pair Green function is the periodic Ewald Coulomb sum:

\[
G(r)=\sum_{n\in\mathbb Z^3}\frac{\operatorname{erfc}(\alpha|r+nL|)}{|r+nL|}
 +\frac{4\pi}{L^3}\sum_{k\ne0}\frac{e^{-|k|^2/(4\alpha^2)}}{|k|^2}
 \cos(k\cdot r)-\frac{\pi}{\alpha^2 L^3},\quad k=2\pi n/L,\quad n\in\mathbb Z^3.
\]

The force is `-g grad G`. The last constant is the uniform-background
contribution. Position-independent self-image constants do not affect this
quench's force or Hamiltonian-drift diagnostic. There is no Yukawa potential,
minimum-image force replacement, artificial wall or softened encounter.
Wrapping selects a chart for the periodic sum and the displayed particles and
does not restrict the particles to a line or sheet.

The implementation truncates real lattice components at two and reciprocal
components at four, using `alpha=.4`. One member of every reciprocal `+/-k`
pair is evaluated with doubled weight. Generated phasor recurrences avoid
one trigonometric call per reciprocal vector. The Ewald decomposition is an
algorithm, not an added physical screening length. There is no rigorous
truncation remainder, so the certified status is **unavailable**.

Translation invariance permits exact reduction to center of mass and relative
coordinate `r=x1-x2`. The center is fixed and `r''=2 F(r)`. The monitored
Hamiltonian is `|r'|^2/4+g G(r)`. Generated velocity-Verlet leaves advance the
relative state. The frame interval is divided into steps no larger than
`.02` and `sqrt(r_initial^3/4)/50`. The schedule resolves close initial pairs
more finely without rejecting, replacing or softening them. A failed trajectory
writes its sample and frame to `classical-pair-failed.txt` and stops the
gallery, so no sample is discarded. Numerical timestep and
interaction-truncation errors have **unavailable** deterministic enclosures.

## Sampling uncertainty and common observable

The sample size is fixed at 4096 before examining results. The deterministic
Park--Miller pseudo-random stream starts at integer seed 104729, and its integer
arithmetic is portable. The confidence statement assumes the declared iid
uniform preparation law, not independence of a finite pseudo-random sequence.

Sixteen bins partition relative `x/L` in `[-1/2,1/2)`, and each bin integrates
over the full transverse torus. These are rectangular **three-dimensional
slab averages**, with widths/L `(1/16,1,1)`, not pointwise line densities. The
reported correlation is `g_bin=16 count/4096`. The initial law has `g=1`, but
the initial finite histogram retains its shot noise. Quantum Fourier voxel
averaging uses exactly these same cells and normalization.

The 61 fixed frames span physical time 0 to 16 and are not an equilibrium
parameter sweep. For every one of the 16 bins at all 61 frames, the plotted sampling
radius is `16 sqrt(11/(2*4096))`. Hoeffding's inequality and a union bound give
failure probability at most `2*16*61*exp(-11)<.05` for the numerical-map bin
probabilities under iid sampling. The draws across frames are dependent, and
the union bound does not require independence between frames. These are
simultaneous statistical confidence intervals, **not deterministic numerical
error bands**. They do not cover timestep error, Ewald truncation, model error
or pseudo-random discrepancy. No extrapolation to exact physical trajectories
or arbitrarily selected frames is certified.

## Derivatives and verification

Retained `gen/gen_classical_pair.f90` definitions emit primal/JVP/VJP leaves.
The periodic force exposes its position JVP on a fixed wrapping chart.
Production force and its tangent share the same Ewald definition. Histogram
binning is discontinuous at cell faces and its ordinary derivative is
unavailable, and neither the histogram nor the adaptive schedule is
differentiated.

`test_classical_pair` checks force oddness, potential evenness, agreement of
different Ewald splittings, an independent energy finite-difference gradient,
force JVP finite differences, primal-leaf JVP/VJP duality, and a short-run
Hamiltonian diagnostic. These are behavioral tests, not certificate proofs.
