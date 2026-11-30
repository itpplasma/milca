# Non-nested equilibrium: NN1

NN1 is the free-B entry of the common equilibrium core. It solves vacuum,
p = 0, in three dimensions and the axisymmetric constant-p', constant-F
restriction used for the Solov'ev reduction. It does not implement general
finite-beta 3D relaxation, current sheets, free-boundary coupling, geometry
sensitivities, inf-sup stability or continuous certificates.

## Pressure model

The axisymmetric restriction has p = p' (psi - psi_boundary) and B.grad p = 0
identically. Nonzero p' together with nonzero Fourier modes is rejected, so no
arbitrary smooth 3D pressure is supplied.

Finite-pressure ideal relaxation must transport pressure with the admissible
variations or constrain it weakly along field lines. Such models admit islands
only with compatible pressure and force balance, and a smooth pressure is
constant on an ergodic connected component. Parallel diffusion is a distinct
transport model. Stepped pressure with conserved regional helicities is MRxMHD,
a different problem with interfaces and traction balance. Zero beta admits
vacuum and force-free fields, of which NN1 solves only the vacuum subclass.

## Discretisation

The chart is cylindrical (R, Z, phi) with FortFEM's meridional complex times
Fourier modes. The poloidal flux density R B_pol lies in RT and B_phi is a
density-mapped DG field. The magnetic state is the closed 2-form
B = curl_n A plus the declared harmonic F_vac/R e_phi, with internal auxiliary
A. For n > 0 the gauge R A_phi = 0 is exact. For n = 0 the scalar R A_phi
carries Dirichlet data. Hence div_n B = 0 is an algebraic identity of the
complex, not a penalty.

`milca_equilibrium_nonnested` stores V2 coefficients for modes 0:N with
B_-n = conjugate(B_n) and the harmonic F_vac/R separately.

## Field equations

The solver minimises the quadratic magnetic energy with prescribed boundary
traces and fixed harmonic toroidal flux. At n = 0 the auxiliary scalar
a = R A_phi satisfies

    int grad v . grad a / R = mu0 p' int R v,
    B_pol = rot90(grad a)/R,  B_phi = F_vac/R,

the Euler-Lagrange equation of the convex axisymmetric magnetic energy minus
the pressure load. The existing MILCA GS solver serves only as an independent
oracle. At n > 0 the gauge a = 0 leaves a positive definite Nedelec curl-curl
operator. A boundary potential is projected with the V1 mass matrix and its
trace fixes normal B. Newton solves the free increment with zero boundary
increment in one step. For coil inputs the exact gauge potential is

    A_R = i R B_Z/n,  A_Z = -i R B_R/n .

No interior coil field or target solution is copied into the solved V2 state.

Helicity is not constrained. Vacuum energy minimisation is therefore neither
topology-preserving ideal magneto-friction nor the full admissible-variation
algorithm of MRX (arXiv:2510.26986, sections III and IV). An open boundary with
external currents need not conserve helicity. Relaxation at exactly conserved
helicity and fluxes on this complex is in
[metriplectic-relaxation.md](metriplectic-relaxation.md).

## Linear solvers and derivatives

The direct path uses threaded MUMPS or SuperLU. Derivatives of a
fixed-boundary solve apply the same symmetric inverse to differentiated
pressure and boundary loads, with `nn_linear_solve` as the shared tangent and
adjoint action. Geometry, topology-change and island-classification
derivatives are not provided. Stress, pressure, gauge and tracing leaves have
generated primal, JVP and VJP families.

The optional iterative path (`field%linear_solver = NN_SOLVER_HX`) solves the
n > 0 curl-curl system by CG with the Hiptmair-Xu auxiliary-space
preconditioner `fortfem_hcurl_auxiliary_space`: vertex-patch Schwarz smoothing
on N_k, the exact Whitney embedding N_1 -> N_k, and nodal gradient and
interpolation corrections solved by smoothed aggregation. Residual refinement
with the same preconditioner precedes the 1e-9 equation-residual gate, and the
HX and direct fields agree to that level. In this 2D meridional problem the
AMD-ordered Cholesky is faster at tested sizes, so HX serves large or
matrix-free systems. At P >= 4 the N_k basis rounding floor of both solvers
lies above the 1e-9 gate.

## Maxwell-stress residual D3

`gen_equilibrium_core` defines one Maxwell-stress tensor from which both the
axisymmetric D3 coefficients and the 3D leaf are derived. The 3D D3 evaluator
integrates it against zero-trace scalar P_k components times Fourier modes. Its
norm is the sum of scalar cylindrical H1 seminorms of the three displacement
components, weighted by R. It removes F_vac/R analytically and normalises by

    sigma = mean(|B-B0|^2)/mu0 + mean(|p|) .

This finite-test-space dual norm is neither the continuum dual norm nor a
majorant. The edge F consistency is exact for the constant-F harmonic.

The core sampler accepts (R,Z,phi), with phi = 0 for two-row queries. The GS
adapter ignores phi and the free-B adapter synthesises its modes. Non-nested
fields expose B and p, not global flux labels or q. The n = 0 primitive serves
only pressure and reduction readback. The coordinate inverse for
mesh lookup is reentrant and independent of magnetic surface labels.

## Reference cases

Solov'ev: R0=6.2 m, a=0.62 m, F=32.86 T m, mu0=1, c=F/(12 R0^3), p'=-16c,
boundary R^2=R0^2+2 R0 a cos(theta), R Z=R0 a sin(theta). Meshes have 8/16/32
radial rings with P2 or P3 geometry and FEEC order. The start is a
nonstationary interior flux perturbation. Fields and flux are compared at 128
fixed interior points with the analytic field and with the GS solver on
64/128/256 boundary segments, as relative RMS poloidal-field and flux errors.

Vacuum: R0=6 m, harmonic F=100 T m, one closed 192-segment filament carrying
5 MA with vertices phi_j=2 pi j/192, R_j=R0+0.02 cos(phi_j),
Z_j=-0.02 sin(phi_j). The polygon is the declared physical source. The
represented annulus has minor radii 0.3 to 1.2 m with the coil inside the
excluded cavity, so every represented cell is vacuum. Discretisation is P2,
4/8/16 radial intervals, 32/64/128 angular vertices, modes 0:3 and 32-angle
boundary Fourier quadrature. The independent field is direct straight-segment
Biot-Savart of the full polygon. Field errors at 64 fixed points use B-B0, not
the toroidal-field scale. Six one-turn return maps use Cash-Karp integration.
O/X points are roots of the full two-dimensional return map, classified by its
finite-difference Jacobian. Island width on Z=0, R<R0 is the width of initial
radii whose unwrapped theta+phi range stays below 2 pi over the trace
duration, with the O-point bracketed inside this range. It is a finite-time
libration diagnostic with a scan resolution and a 32/64-turn consistency check,
not an infinite-time separatrix width.

Gates: island width within 4 mm between FEEC and direct tracing and within
3 mm between trace refinements, field error below 1% of the coil-field scale,
converging D3, decreasing quadratic functional and 1e-9 equation residual per
mode solve, and the divergence identity to rounding. Storage is linear in
cells and retained modes.

Tangential FEEC jumps limit smooth-stepper accuracy, so the direct-field
integration rate does not transfer to FEEC trajectories. Field and map ladders
combine spatial and fixed Fourier and input projection errors without bounding
each contribution, and a small residual is not a field or island-width
certificate.

## Axisymmetric error bound

`nn_axisymmetric_error` (`src/mhd/nonnested_error.f90`) uses FortFEM's
patchwise RT_k flux recovery for -div(grad psi/R) = mu0 p' R on the
isoparametric meridian cells. It bounds the energy error to the continuous
solution with the same discrete Dirichlet trace. Integrals use meridian
quadrature, so the claim is `practical-fixed-dirichlet-trace`. The Solov'ev
test requires containment and efficiency index <= 1.2 on every mesh, plus
rounding-level recovery of the nonzero harmonic flux on an affine P3 space and
of the zero field on curved P3 geometry.

A global Friedrichs constant C_F on curved P3 cells inflates the source
oscillation term and the index, independent of quadrature order and trace.
FortFEM instead pulls the oscillation back to the straight vertex triangle,
with whole-cell Bernstein bounds on the Jacobian spectral norm and positive
determinant and the directly integrated reference residual norm. This holds
without convexity of the curved cell. Inconclusive determinant hulls keep the
global constant. The derivation is FortFEM `doc/MAPPED_OSCILLATION.md`.

The n > 0 vacuum modes have no bound. FortFEM's meridian H(curl) bound applies
only with the projected tangential trace, whose projection error is unbounded.

The mapped phi-dependent domain is in [nn1-mapped-3d.md](nn1-mapped-3d.md),
and the resistive relaxed lane NN2 in
[equilibrium-nonnested-nn2.md](equilibrium-nonnested-nn2.md).
