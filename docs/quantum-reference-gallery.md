# Q0: periodic quantum two-electron quench

The reference is an interacting quantum two-electron Coulomb quench in a
periodic **three-dimensional** box with a uniform neutralizing background. It
evolves a many-body wavefunction, not particle trajectories or an imposed
exchange/correlation hole. Box, coupling, initial preparation and the sixteen
relative-position bins match [the classical pair experiment](classical-pair.md).
Both start from an uncorrelated opposite-spin pair, and the same bare Coulomb
coupling is switched on at time zero. Opposite spins isolate interacting
diffraction and correlation from same-spin exchange. Localized exchange
scattering is the separate case [Q1](coulomb-encounter.md). The quench is a
microscopic correlation reference, not incoming wave-packet scattering,
thermodynamic Debye shielding or a finite-temperature equilibrium plasma.
The app is `quantum_reference_demo`, configured by namelist.

## Model and preparation

The shared Fock engine admits arbitrary spin-orbital lists at fixed particle
count. This experiment selects N=2 with one up-spin and one down-spin
electron. Spatial orbitals are

\[
 \varphi_{\mathbf n}(\mathbf x)=L^{-3/2}
 e^{2\pi i\mathbf n\cdot\mathbf x/L},\qquad
 |n_\alpha|\leq K,\quad\alpha=x,y,z.
\]

The default cube half-width K=2 retains 125 spatial momenta, K=1 and K=3
retain 27 and 343. Spherical 7/19/27-momentum sets serve as small full-Fock
comparison fixtures. The nonrelativistic Hamiltonian has kinetic energy
\(\hbar^2|\mathbf k|^2/(2m)\) and the **unscreened** periodic Coulomb
coefficients \(4\pi g/(L^3|\mathbf q|^2)\) for nonzero transfer. The removed
zero mode declares the neutral background and potential gauge, not Debye
screening. The shared Fock generator owns the coefficients and CAR signs.

Total momentum and both spin counts are conserved. The initial zero-momentum
Slater determinant therefore lies in the exact invariant sector
\(|\mathbf n\uparrow,-\mathbf n\downarrow\rangle\), of dimension 125 in the
default basis. The ordered-sector constructor uses the same kinetic and
Coulomb leaves as the full Fock engine without a bitmask basis or pair-integral
tensor. Restriction to this exact sector does not approximate the
finite-basis model.

Default parameters are L=2*pi, m=hbar=1, g=2 and t=0..16 in reduced units. A
reference length ell0 and mass m0 give the time unit `t0=m0*ell0**2/hbar0` and
coupling unit `hbar0**2/(m0*ell0)`.

The default state is the k=0 opposite-spin Slater determinant. It has uniform,
independent initial positions and zero momentum, matching the positive initial
Wigner preparation of the classical experiment. General complex amplitudes may
be supplied by integer momentum triplets in the invariant sector. Momenta
outside the retained cube and duplicate triplets are rejected. Raw amplitudes
are kept, and expectation values divide by the exact initial squared norm.

Sector amplitudes refer to ordered states
`a_dagger(k,up)*a_dagger(-k,down)|0>`. Full-Fock amplitudes use increasing
orbital order, so comparison needs the creation-order sign. Applying that sign
twice changes the interference.

## Observables and matching bins

Write the sector coefficients as c_n and their initial squared norm as Z. The
unlike-spin relative pair density, normalized to the uniform law, is

\[
 g_{\uparrow\downarrow}(\mathbf r)
 =Z^{-1}\left|\sum_{\mathbf n}c_{\mathbf n}
 e^{2\pi i\mathbf n\cdot\mathbf r/L}\right|^2.
\]

Both one-body densities are exactly V*n_sigma=1 by normalization, translation
symmetry and fixed spin count. Each paired spin orbital has occupation
|c_n|^2/Z. Same-spin pair density vanishes because there is one particle of
each spin.

The binned pair quantity averages over a relative-x window of width L/16 and
the full transverse torus. It integrates the same three-dimensional pair law
as the classical histogram. A Fourier transfer d acquires the exact factor
product over axes of `sinc(pi*d_alpha*w_alpha)`, with w=(1/16,1,1). Complete
transverse periods eliminate nonzero transverse transfers exactly. Bin centers
are `x/L=-1/2+(j-1/2)/16`, j=1..16.

The unlike-spin cumulant is C_updown=g_updown-1. The same-spin Wick cumulant
is -1+|sum_n p_n exp(2*pi*i*n.r/L)|^2, with p_n=|c_n|^2/Z, averaged over the
same window. It records fixed-number correlation beyond the Wick product, not a
same-spin pair-density hole. Wick products are observables here, not a
dynamics closure. Fixed-N pure states and fractional grand-canonical
occupations have different contraction identities, so a fixed-N identity is
never applied to a finite-temperature ideal-gas Wick state. The noninteracting
comparison uses the same engine at zero coupling with identical amplitudes and
bins.

## Deterministic numerical bands

The shared Hermitian evolution checker supplies a continuous-time Hilbert
radius r around the reconstructed candidate for its binary64 Hamiltonian.
Strict assembly encloses the mathematical finite-basis Coulomb matrix. If delta
bounds the Frobenius norm of the difference between these matrices, unitary
perturbation adds the radius `t*delta*sqrt(Z)/hbar`, evaluated at the exact
represented step times. The checker uses deterministic aggregate-rounding
actions (Tier D) by default and dense outward actions (Tier S) as an audit,
both within these budgets.

For a candidate squared norm z and a bounded observable A,

\[
 |\langle\psi,A\psi\rangle-\langle\psi_h,A\psi_h\rangle|
 \leq\|A\|(2\sqrt z\,r+r^2).
\]

Division by Z gives the normalized expectation budget. An occupation
projector has norm 1. A point pair-density observable in this sector has norm
at most the number of momenta. Full-transverse averaging makes its matrix block
diagonal in (n_y,n_z), so the norm is at most the largest number of n_x values
in a block, **5 for the 125-mode cube**. This follows from the matrix row sums
and |sinc|<=1 and holds for arbitrary sector amplitudes. The exchange-amplitude
observable has norm 1, and its squared-modulus error is bounded by the
expectation budget times `(1+z/Z)`.

FortSym generates strict complex products, normalization, Fourier phases,
observable budgets and curvature sums. The full-RDM path contracts gamma/Gamma
with the shared Wick source and does not replace Gamma by a closure. It
requires distinct momentum/spin orbitals and a complete, unique list of ordered
pair labels.

Connected bands enclose whole displayed cells in the centre coordinate. For
Fourier coefficients a_d the curvature bound is
M = `sum_d (2*pi*d_x)**2*(abs(Re(a_d))+abs(Im(a_d)))`, and the band adds
M*gap^2/8 for the largest represented plotting gap. This concerns the smoothly
translated slab functional, not a coarse histogram read as a point density.

The requested radius is 1% of scale 1 plus an absolute floor 1e-12. A
Hamiltonian row-norm scale sets the starting step count, which doubles until
all bands and occupations meet the target. Finite-basis-to-continuum error,
model inadequacy and input uncertainty are unavailable. Basis differences are
refinement indicators, not certified remainders.

## Derivatives

Generated smooth observable leaves expose primal/JVP/VJP with the real
Euclidean pairing. Shared evolution supports equation-level Hermitian tangent
and initial-state adjoint paths. Observable sensitivity bands and certified
Hamiltonian-parameter gradients are unavailable.
