# Fermionic finite-basis microscopic reference

The reference stores the complete fixed-N fermionic state in a supplied set of
M spin orbitals. Neither N=2 nor a two-level sector is built into the engine.
It supplies many-body Hamiltonian actions, exact CAR scheduling and a periodic
3D jellium model. It applies no correlation closure. Hamiltonian coefficients
are real Hermitian. States and density matrices use separate real and
imaginary arrays.

## Basis and Hamiltonian convention

Orbital 1 is the least significant occupancy bit. Determinants are

    |S> = a_i1^dagger ... a_iN^dagger |0>, i1 < ... < iN.

Masks are sorted numerically. Creation and annihilation phases are
(-1) to the number of occupied lower orbitals. Operator words are written
left-to-right and applied right-to-left. Repeated creation of an occupied
orbital and annihilation of an empty orbital give zero.

The Hamiltonian is

    H = sum_ij h_ij a_i^dagger a_j
        + (1/4) sum_ijkl v_ij,kl a_i^dagger a_j^dagger a_l a_k.

Here h is real symmetric, and v is antisymmetric separately in ij and kl, with
v_ij,kl=v_kl,ij. The input stores only the ordered-pair matrix i<j,k<l in
lexicographic pair order. Its Hamiltonian coefficient is one because the four
antisymmetric permutations cancel the displayed 1/4. This represents the
general interaction tensor without cutoff.

The integer-mask backend accepts 1<=M<=62 and 0<=N<=M, a backend limit and not
a physical one. Combinatorial dimension D and caller-supplied byte budgets are
checked before enumeration and allocation, with integer intermediates bounded
before each multiplication. The basis payload is 8 D bytes plus two integer
pair-index arrays. The Hamiltonian payload is 24(M^2+P^2) bytes for binary64
candidates and two-endpoint interval packets, P=M(M-1)/2. A dense many-body
output is optional, caller-owned and additional.

## Periodic 3D jellium

A spin orbital is V^(-1/2) exp(i k dot x) times an up/down spin state in a cubic
periodic cell, V=L^3 and k=2 pi n/L. The constructor accepts arbitrary distinct
integer 3-vectors n and spin labels +1/-1. Equal momentum with different spin
is permitted. L, hbar and mass are positive and the Coulomb coupling g>=0.
Integer mode components are bounded by 10^6 so every squared transfer norm is
exact in binary64 and integer products cannot overflow.

The diagonal kinetic energy is hbar^2 |k|^2/(2m). The unscreened interaction
Fourier coefficient is 4 pi g/(V |q|^2) for q!=0. The q=0 mode is removed by the
uniform neutralizing background. Momentum is conserved exactly, and the
antisymmetrized pair matrix is direct minus exchange, each with its spin
Kronecker delta. No Yukawa force, Debye length, softening or 1D particle line
enters. The energy excludes the additive background constant. The plane-wave
Hamiltonian and zero-mode convention follow the
[Georgetown jellium lecture](https://site.physics.georgetown.edu/~jkf/grad_quant2/html/lecture37.html).

The model is the Galerkin projection onto the supplied finite orbital list.
Strict interval leaves enclose its exact coefficients, reading binary64
L, hbar, m, g as exact reals and pi as the mathematical constant. These
physical coefficient packets are distinct from candidate coefficient
arithmetic. Removing
modes changes the model. Cutoff comparisons are experiments unless a separate
remainder theorem is supplied.

Finite-basis matrix elements and actions are certified-discrete when their
strict queries succeed. Continuum momentum-cutoff, thermodynamic-limit, omitted
radiation/relativity, physical-data and model-reduction bounds are unavailable.
Time evolution and its error control belong to the quantum-evolution consumer.
Energy or norm conservation implies no trajectory band.

## Actions, blocks and correlations

`fock_matvec` applies H to a complex vector without assembling the many-body
matrix. A shared CAR transition iterator scans occupied annihilation indices
with no per-action allocation. The reference stores the pair coefficient matrix
and is not a full four-index tensor backend.

A selected determinant block is assembled without the full D-by-D matrix. Its
`invariant` flag is true only when every outgoing term lands in the selected set
or has an exact-zero coefficient packet. This is a sufficient structural
zero-leakage proof. Invariance that depends on cancellation may stay unproved.
A block with `invariant=false` is a projection and does not describe closed
parent dynamics. Indices must be distinct and valid.

`assemble_jellium_pair_sector` builds the total-momentum-zero, one-up/one-down
sector directly from a unique 3D integer mode list of length K into
caller-preallocated candidate and strict K-by-K matrices. The basis is
|n up,-n down>, so no determinant sign enters. Diagonal entries are two kinetic
energies, off-diagonal entries the Coulomb coefficient of the momentum
transfer. Opposite spins remove exchange and q=0 stays absent. This is exactly
the corresponding sector of the parent Hamiltonian. Symmetric spatial-mode
lists give 7, 19 and 27 states. The constructor allocates no determinant basis
or pair tensor and has no 62-bit limit. Its output payload is 48 K^2 bytes,
checked with overflow-safe division before numerical work. With
`certify=false` it returns identical candidates and entire interval packets
flagged unavailable. Strict construction is the default. The
neutral-background energy does not make H positive semidefinite. Composed
parameter derivatives of this constructor are unavailable, while its generated
physics leaves have primal/JVP/VJP.

A canonical determinant may differ in sign from a physically ordered
|k up,-k down> pair, so relative-coordinate Fourier amplitudes carry that
orbital-order sign. `fock_pair_action` computes A_second A_first psi for
arbitrary complex weighted annihilators and returns amplitudes in the
fixed-(N-2) residual basis on the same M orbitals. It skips only exact-zero
candidate amplitudes, and its interval version only exact-zero interval
packets. This gives pair-density queries without a two-body density matrix.
Its triple-product accumulation has generated primal/JVP/VJP/interval leaves.

For arbitrary complex psi, `fock_rdms` returns

    gamma_ij = <a_j^dagger a_i>,
    Gamma_ij,kl = <a_k^dagger a_l^dagger a_j a_i>.

Gamma is stored in ordered-pair form, and the full ordered-tensor trace is
twice the pair-matrix trace. No normalization is imposed: Tr gamma=N||psi||^2
and Tr Gamma=N(N-1)||psi||^2. For a normalized fixed-N state,
sum_a Gamma_ia,ka=(N-1)gamma_ik. A Slater determinant obeys the Wick identity,
while a correlated state keeps its complete two-body correlations.
`fock_operator_expectation` computes Tr(rho O) for a complete density matrix,
and `fock_density_rhs` computes -i[H,rho]/hbar without discarding entries.
These actions do not assert positivity or N-representability of supplied
density data. Density normalization belongs to the caller.

## Sector bases, coupled actions and factorized RDMs

`init_fock_sector_basis` accepts a strictly increasing list of N-particle masks
(a symmetry sector or a union of sectors). Model preparation indexes the
nonzero one-body and pair coefficients, counted in the byte budget.
`fock_matvec_between(_interval)` applies H from one basis to another using only
those coefficients and fails if a nonzero term leaves the target basis.
`fock_matvec` and `fock_matvec_interval` are its square special case, with
sums equal to a full scan except for skipped exact-zero terms. Full-scan
schedules (assembly, blocks, JVP/VJP, density commutator) reject sector bases,
which would drop out-of-basis targets. `add_fock_one_body` adds exact binary64
one-body data, such as an external potential, to the candidate and outward to
the interval packets.

`fock_rdms` groups the amplitudes `<r|a_j a_i|psi>` by the (N-2)-particle
residual r,

    Gamma(p,q) = sum_r conj(A_q(r)) A_p(r),

at cost `sum_r s_r^2`, where s_r is the number of pairs reaching r.
`fock_transition_rdms` returns the same quantities for a bra/ket pair, and
`fock_rdm3_entries` returns the 3-RDM as sparse coordinates. The interacting
jellium cell ([jellium-cell.md](jellium-cell.md)) consumes them.

## Observable bounds and derivatives

`fock_rdms_interval` encloses strict arithmetic at the binary64 candidate c
plus an optional caller-proved complex Hilbert-norm state radius epsilon.
Each CAR word has operator norm at most one, so

    |<psi,O psi>-<c,O c>| <= (2||c||+epsilon) epsilon.

The candidate norm and enlargement are evaluated outward. The bound holds for
each real and imaginary RDM component separately, not for an arbitrary
subsequent contraction. epsilon=0 gives candidate-only intervals. A downstream
observable adds its own operator-norm amplification and the state error once.
The squared-norm observable of A_second A_first has operator norm at most
||first_weights||_2^2 ||second_weights||_2^2.

The strict pair action also accepts interval coefficient and state coordinates.
It encloses that coordinate box and claims no Hilbert error radius or
normalization. Other density actions and their sensitivities have no strict
check.

Scalar physics and accumulation leaves have FortSym primal/JVP/VJP definitions.
Composed matrix-free JVP/VJP actions exist for symmetric real h/v and complex
state coordinates. The pairing is real Euclidean for real/imaginary state
components and Frobenius for symmetric coefficient matrices, and the VJP
projects onto symmetric matrices. Mode, spin and basis selection is fixed under
differentiation. The composed derivative of the generic pair query is
unavailable. No physical trajectory adjoint or certified sensitivity follows
from these discrete actions.
