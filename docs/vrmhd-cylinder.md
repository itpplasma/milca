# Helically symmetric straight-cylinder flux-pumping case

This case is the 2D part of RM-B8 and RM-B10 in
[the MHD design](nonlinear-resistive-mhd.md) (milestone RM2): a periodic
straight cylinder driven by a fixed loop voltage, restricted to the helicity
of the m/n = 1/1 mode. The setup below is complete, so other codes can run
the same case.

On [the model ladder](nonlinear-resistive-mhd.md#model-ladder-on-the-resistive-time-scale)
this case is rung L1, the cheap mechanism model: it isolates the saturation
of the 1/1 mode, its electromotive force, `eta(T)` and anisotropic conduction
at the cost of a 2D problem, and it contains no toroidal effect.

## Geometry, units and symmetry

Minor radius `a = 1`, axial period `2 pi R0` with `R0 = 10`, axial field
`Bz(a) = 1`, `mu0 = mi = 1` and mass density one, so that time is in Alfven
times `a sqrt(mu0 rho)/B0`. Fields depend on `r` and `theta - z/R0`, the screw
symmetry `xi = (-k y, k x, 1)` with `k = 1/R0` of `gs_symmetry_t`. The section
uses the closed coordinate coframe of [the section contract](vrmhd-section.md),
which the Fourier operators of RM3 also need. The wall at `r = a` is an ideal
no-slip conductor with fixed temperature.

## Profiles

`vrmhd_cylinder_profiles` builds the profiles by this recipe
(uniform perpendicular conductivity `K`, heat source
`S0 (1 - tanh((psi_N - 0.3)/0.1))/2`, Ohmic current `j ~ T^(3/2)`, `psi_N`
of the same current, iterated to a fixed point on a uniform radial grid with
trapezoidal integrals). With `q0 = 0.9` on axis the edge value is
`q_a = 3.352` and `q = 1` lies at `r = 0.264`, `rho_p = 0.355`. The
temperature is scaled to the poloidal beta `beta_p` and enters as
`Te = Ti = T/2`, with `T = p` for unit density.

The full-MHD state needs radial force balance, which the reduced models do not.
With `p = T`, the axial field follows from
`d(p + Bz^2/2)/dr = -B_theta J_z` and `Bz(a) = 1`. The resulting poloidal
current `J_theta = -dBz/dr` is kept by the prescribed source
`Js = J_theta e_theta`. An optional central current source
`S_j(psi_N) e_z` adds to `Js` at fixed total current. The loop voltage
drives `E_z = eta (J_z - S_j)`, which is uniform for
`eta = eta0 (Te/T0)^(-3/2)` with `eta0 = 1/S` at the axis.

Here `q = r Bz/(R0 B_theta)`, while the reduced models use `Bz = 1`. The two
differ by `|Bz - 1| = O(B_theta^2)`, about `1e-3` at `beta_p = 1`. The m = 1
growth rate is sensitive to this, changing by about 1 % per 0.1 % change of
`q`, so full MHD and reduced MHD differ slightly even on converged meshes.

## Closures and sources

| quantity | value |
|---|---|
| resistivity | `eta0 (Te/T0)^(-3/2)`, `eta0 = 1/S = 1e-6`, `T0 = Te(0)` |
| viscosity | constant, `Pm/S` with `Pm = 10` |
| perpendicular conduction | `chi = 2.4e-5` in `d_t T = chi lap T`, hence `1.5 chi` in the internal-energy form |
| parallel conduction | constant, `chi_par/chi_perp = 1e6` |
| Ohmic heating | `ohmic_fraction = 0` by default |
| heat sources | `Qe = Qi = -div(n chi grad Ts)` of the initial profiles |

The heat sources make the initial temperature stationary under perpendicular
conduction. The initial temperature is a flux function and has no parallel
gradient. With
`ohmic_fraction = 0` the Ohmic power leaves the system as an explicit ledger
entry ([weak form](vrmhd-weak-form.md#mixed-current-and-energy-exchange)).

## Mesh

`vrmhd_cylinder_mesh` triangulates the disk in rings at given radii. The
number of points per ring starts at a given count and doubles where the arc
length exceeds a given multiple of the radial step, so radial refinement at the
`q = 1` layer does not force the same azimuthal resolution. The wall is a
polygon through the ring points.

## Stationary solve

`vrmhd_steady_solve` (module `milca_vrmhd_steady`) finds driven stationary
states of the section, `R(U) - V h.W = 0` with the Coulomb multiplier of
[the stationary wrapper](vrmhd-section.md#boundary-and-stationary-gauge), by
pseudo-transient continuation: each step solves
`(R_U + M/dtau) dU = -R` with a supernodal direct factor whose ordering and
matching are analysed once and reused, since the Jacobian pattern is fixed.
The pseudo step grows by a constant factor unless the residual rises by more
than a factor of ten, and is halved otherwise. Beyond `dtau = 1e8` (a hundred
resistive times) a step counts as Newton, and the solve is converged when a
Newton step changes no field by more than `1e-8` of its scale (the Alfven
speed for the velocity). The Ampere rows reach their roundoff floor long
before the others, so a residual-norm test alone does not terminate.

At low beta the density is weakly determined. The pressure must absorb the
discretisation error of `J x B`, whose scale is `beta` times smaller than the
magnetic pressure. Pure Newton steps then change the density by tens of
percent on coarse meshes and leave the region of the linear model, while the
pseudo-transient path does not. A small particle diffusivity
(`density_diffusion = 1e-6`) is part of the case.

`vrmhd_steady_spectrum` returns eigenvalues of `M x_t = -R_U x` about a
stationary state nearest a real shift `sigma` by Krylov-Schur iteration on
`(R_U + sigma M)^(-1) M`. Fixed coefficients, optionally frozen fields and the
gauge multiplier carry no mass. Each `m >= 1` eigenvalue of the section is
double, because the stationary state is invariant under rotation of the
section, and the pair is returned as a nearly real conjugate pair.

## Reference values and resolution limits

The discretisation is the mixed family with thermodynamic degree two on rings
clustered at the `q = 1` radius (strength 3, uniform fraction 0.3).
The m = 1 growth rate with frozen temperatures at `beta_p = 0.01` is compared
with the visco-resistive reduced-MHD eigenvalue `7.218665e-4 / tau_A` of the
same profiles (Chebyshev eigenvalue solver).

Parallel conduction along the discrete field, whose radial component is a
discretisation error, adds a spurious perpendicular conductivity of order
`chi_par (B_r/B)^2`. At `chi_par/chi_perp = 1e6` a relative error of `1e-4`
in `B_r` already matches `chi_perp`, so the stationary temperature and `q`
depend on the mesh. This is the RM-B3 question of the design on an unaligned
mesh.

## Diagnostics and time evolution

`q` at `r = 0.1` is taken over the annulus 0.09-0.11 from the mean of
`B_theta/r`. The magnetic and kinetic energy of the `m = 1` part is the
Fourier projection on 400 annuli. An evolution starts from the stationary
state seeded with its unstable eigenvector.

The BDF2 Newton systems are solved by FGMRES on the exact Jacobian-vector
product, preconditioned by a lagged supernodal factor of the assembled
Jacobian. The factor is replaced when the BDF shift changes by more than
`shift_tolerance`, after `lag` linearizations, or when the previous solve
needed more than `krylov_refactor` (8) products. Perturbed or grown pivots are
accepted (`verify_perturbed`, `pivot_growth_limit`), since FGMRES iterates on
the original matrix. The residual and its Jacobian-vector product evaluate the
pointwise form once per test slot and contract it with the basis.

## Rotational symmetry

A mode `(m, n)` repeats after a rotation by `2 pi/m`. `vrmhd_rotation`
returns this rotation as a sparse matrix on the unknowns of a mesh that repeats
as well, and `vrmhd_rotation_reduction` the basis of the fields that it leaves
unchanged. An evolution in this basis has `m` times fewer unknowns and excludes
modes that do not repeat.

## Program

`helical_evolution` ([input](../doc/user/mhd/nonlinear.md#mode-of-one-helicity-in-a-cylinder))
goes through four steps:

1. The axisymmetric stationary state for `q = q0 (1 + (r/w)^(2p))^(1/p)` or for
   the profiles above.
2. Its eigenvalues next to a given rate. A mode that the rotation by `2 pi/m`
   changes belongs to a cylinder `m` times as long and is marked `m`.
3. BDF2 evolution of the fastest mode that repeats, in the basis above.
4. Eigenvalues about the final state, held fixed.

Step 4 does not first solve for a stationary island. A turned island is
stationary as well, so the Jacobian is singular there and Newton's method
diverges. For the same reason one rate of an island next to zero belongs to
its rotation and measures the error of the mesh.

The `(2, 1)` tearing mode of the
[example](../examples/stability/helical_tearing.nml) is
[compared with reduced MHD](stability-benchmarks.md#tearing-mode-of-a-cylinder-in-full-mhd).
