# Lessons: free-boundary equilibrium against VMEC

Physics area: axisymmetric free-boundary equilibrium with external coils given
as an mgrid (MAKEGRID's tabulated coil-group fields), solved by MILCA's
Eulerian Grad-Shafranov solver (`gs_free`). The solver can take VMEC's
constraint set: pressure p(s), enclosed toroidal current I(s) in the
normalised toroidal flux s = Phi/Phi_edge, and the edge toroidal flux
Phi_edge.

Reference: VMEC2000 on the DIII-D deck of its example set (`input.DIII-D`,
`lasym = T`, `mgrid_d3d_ef.nc`). Each cause below says whether the reference
can be fixed (implementation) or is limited in principle (representation).

## 3. Different model or convention in the reference

### 3.1 VMEC's boundary at or beyond the separatrix (limit in principle)

The VMEC2000 DIII-D deck puts its boundary on the near-double-null separatrix
of its own coil field: with VMEC's coil currents, p'(psi_N) and FF'(psi_N) the
separatrix encloses slightly less toroidal flux than PHIEDGE, and the X-points
lie just outside VMEC's top and bottom corners. A Fourier boundary cannot form
an X-point, so VMEC converges to a boundary whose corners are rounded and
which encloses more flux than closed surfaces allow. At the full flux the
corner curvature and q(0.99) keep growing with mpol. At 0.95 PHIEDGE they
converge.

Rule: a free-boundary reference must have its boundary inside the separatrix
of its coil field. Check this with MILCA's X-point search before comparing.
The benchmark case is the same deck at 0.95 PHIEDGE.

### 3.2 Edge pressure against the vacuum (VMEC: balanced through F)

VMEC2000 adds the edge pressure to the vacuum pressure balance
(`funct3d.f`: `pgcon = bsqvac + presf_ns`), so a constant pressure shift
leaves the boundary and axis unchanged and changes only beta. The balance is
taken up by B_phi through the plasma's F, not by the shape. MILCA's
Grad-Shafranov equation sees only p', so a pressure jump at Gamma_p carries no
current sheet and MILCA behaves like VMEC2000. Physically,
[[p + B^2/2 mu0]] = 0 requires a sheet, poloidal (F jump), toroidal (B_pol
jump) or both.

### 3.3 VMEC++ and VMEC2000 differ in the edge-pressure model

VMEC++ dropped VMEC2000's `presf_ns` term from the outside pressure
(`ideal_mhd_model.cc`). It balances B_vac^2/2 mu0 = p + B^2/2 mu0, so
p(1) > 0 is a real jump against the vacuum, carried by a surface current. The
two codes then disagree on the boundary at the 10 mm level and agree for
p(1) = 0. Free-boundary comparisons with p(1) != 0 must state the edge model.

### 3.4 Other codes on the same case

- **VMEC2000:** bilinear mgrid interpolation (cause 4.1).
- **VMEC++:** interpolates the mgrid cubically. The edge-pressure model
  differs (3.3).
- **DESC:** the VMEC-input EXTCUR parser read one assignment per line and took
  the next index as a current. The free-boundary driver has no sheet current,
  so with p_edge != 0 the boundary residual cannot vanish. Its pressure
  residual is normalised by the toroidal B^2, which makes it weak on the
  poloidal balance, and the proximal least-squares solve stalls.
- **GVEC:** the VMEC converter dropped the asymmetric modes for LASYM = T
  without RBS/ZBC input.

## 4. Resolution of MILCA or of the reference

### 4.1 VMEC2000 interpolates the mgrid bilinearly (fixable)

`NESTOR_vacuum/becoil.f` interpolates B_R, B_phi and B_Z of the mgrid
bilinearly. The error is O(h^2), about 2e-4 of |B_pol| on the DIII-D plasma
boundary, and the free-boundary equilibrium responds strongly: it dominates
the axis difference to MILCA on the mgrid as given. VMEC2000 must be
converged in the mgrid spacing (h^2) as well as in ns (ns^-2) and mpol. A
global spline (quintic tensor spline) is not a valid refinement: the
near-singular nodes next to coil filaments make it ring across the grid.

MILCA integrates the poloidal flux psi_g per coil group from B by least
squares over coil-free grid edges, with fourth-order edge integrals, excluding
nodes next to a coil. It then interpolates psi_g with degree-5 tensor Lagrange
polynomials (`gs_coils`, kind `grid`). Rule: never interpolate a tabulated
vacuum field at less than fourth order.

### 4.2 VMEC's radial discretisation of the current (resolution)

VMEC's output `ctor` differs from the input CURTOR by an O(ns^-2) radial
discretisation error. Rule: compare against the input constraint, not against
VMEC's output of it.

### 4.3 q readback on uniform rho levels

Reading q on levels uniform in rho = sqrt(psi_N) makes the cubic integral
Phi = int 2 pi q dpsi too coarse near an edge where q grows quickly. s_tor
then comes out low and q(s_tor) high near the edge, which mimics a solver
error. Levels packed towards the edge, rho_j = sin(pi x_j/2), remove it.
`grad_shafranov_phase1_edge_readback_app` checks that contour and region
toroidal fluxes agree on a steep-edge D shape.

### 4.4 Resolution of the profile law

In the current mode the law p'(psi_N), FF'(psi_N) is rebuilt from VMEC's
p(s), I(s) on knots in psi_N. The steep near-axis p' makes the knot count a
resolution parameter. Knots packed at both ends,
s_j = (1 - cos(pi j/(n - 1)))/2, converge in n. Rule: a law rebuilt from
another code's profiles is converged in its knot count like any other
resolution.

## 6. Inconsistent input data

Profiles rebuilt from the wout file (I(s) from the half-grid `buco`
extrapolated to the edge, p(s) from `presf`) agree with VMEC's input
polynomials inside but not in their edge derivatives. Duplicate nodes in a
rebuilt table make cubic Lagrange interpolation blow up FF'.

Rules:
- Take a reference's profiles from its input (AM, AC with CURTOR for VMEC),
  not from its output.
- `gs_read_current_target` rejects nodes closer than 1e-9.

## 7. Solver lessons

- **Picard on the profiles is unstable.** It amplifies a deviation several
  fold per pass, even when started at the fixed point, because the flux depth
  and I_p respond strongly to a law in physical units. Anderson acceleration
  converges.
- **Double null.** With two nearly equal X-points the bounding one changes
  between iterations. `two_xpoints` takes the saddle with the larger
  axis_sign*psi.

## Rules

1. **Well-posed references only.** Before a free-boundary comparison, check
   that the reference boundary lies inside its separatrix.
2. **Reference convergence includes its auxiliary data.** Converge the
   reference in ns and mpol, and also in its coil-field interpolation.
3. **Compare against input constraints, not output.** Use the reference's
   input profiles and currents, not quantities rebuilt from its output.
4. **No tuning of MILCA towards an unconverged reference.** A remaining
   difference is attributed only after the reference's own errors are
   measured.
