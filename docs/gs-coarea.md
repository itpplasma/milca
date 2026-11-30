# Native P2/P3 coarea evaluation

`milca_gs_coarea::gs_level_coarea` evaluates

\[
K(\psi_s)=\oint_{\psi=\psi_s}\frac{dl}{R|\nabla\psi|},
\qquad q=\frac{FK}{2\pi}.
\]

The flux has a strict interior minimum at the magnetic axis and increases
outwards. `R` is positive. The fixed geometry is an affine or isoparametric
triangular mesh with six P2 or ten P3 nodal coefficients per cell, shared
globally on faces. Gradients and Hessians come from the same native polynomial
as the contour, with no smooth interpolant over a P1 or P2 state.

## Contour quadrature

Edges are filtered by precomputed polynomial ranges. Contour intersections
with mesh faces are located, their polar angles sorted, and each smooth cell
arc is integrated with FortNum Gauss–Legendre quadrature. The per-arc Gauss
order is the integer quotient of the `angular_points` budget by 16. A contour
wholly inside the axis cell uses sixteen regular angular sectors. A
constant-Dirichlet outer contour is integrated directly along its boundary
faces. On curved cells, roots are found in the affine chart of the reference
polynomial and every quadrature weight is multiplied by
`det(DX)/det(DA)*R_chart/R_physical`, the change of variables of the coarea
measure, including the boundary contour. Physical volume and toroidal flux use
the same isoparametric map.

P3 edge and ray roots use FortNum Lagrange interpolation and Brent solves,
split at the polynomial's stationary points so every crossing is found. P3 ray
evaluation caches the cell polynomial coefficients contracted from FortFEM's
generated basis jets, with FortSym-generated value/gradient leaves compared
against the direct-basis schedule (`reference_cubic=.true.`). The exported
axis location uses local quartic recovery, while contour levels and axis q use
the represented element minimum.

## Derivatives

The nodal/level JVP differentiates the converged contour equation, including
axis displacement and the Leibniz terms at moving mesh-face intersections.
Endpoint weights use the native face intersection point directly. These terms
contain the difference of the two one-sided coarea weights, and dropping them
differentiates a different map. `gen/gen_gs_coarea.f90` holds the mathematical
leaves and emits primal, JVP and VJP leaves through FortSym. The assembled JVP
exists for P2 affine geometry under Euclidean nodal/level pairings. The
assembled VJP, the shape derivative and P3 contour derivatives (status 20) are
unavailable. Geometry is inactive.

## Domain of validity

Supported contours are closed, nested, regular and star-shaped about the
native axis, with an outward-monotone polynomial trace in each cell used by an
arc. A contour through a mesh vertex, a tangent face intersection, a
missing/open contour, an axis cusp, or a boundary endpoint with zero one-sided
gradient returns failure. A P2 corner cell with two constant-Dirichlet edges
and a vanishing endpoint gradient therefore has no finite boundary coarea.
These are qualifications of the representation, not of the smooth
Grad–Shafranov equilibrium.

Values and derivatives are numerical candidates. Successive quadrature orders
give an indicator, not an interval remainder. Nodal interpolation, mesh faces
and the straight boundary polygon contribute separate errors. Field, current
and force errors are not bounded here.

## Equilibrium readback

`milca_gs_readback::read_gs_equilibrium` combines the contours with the
constant FFprime law and returns signed q, the physical axis, volume and full
edge toroidal flux. Zero radial/angular settings select
`max(17,ceil(sqrt(Ncells))+1)` radial samples and the angular budget
`16*(degree+2)`, so radial spacing follows the element scale and each cell arc
gets Gauss order `degree+2`.

The radial grid is uniform in `rho=sqrt(s_pol)`. Two-point Gauss quadrature of
the local cubic interpolant of `F*K*dpsi/drho` gives cumulative Phi, and the
rho factor gives the axis zero measure. Element-area quadrature (Duffy order
`degree+2`) independently gives Phi_edge and volume, and `flux_consistency`
reports its relative difference from the contour integral. Normalized s_tor
and Phi_edge give Phi(s). Nonmonotone cumulative profiles fail.

`gs_readback_q` evaluates a local four-node cubic in s_tor with one-sided
stencils at the endpoints and returns NaN outside [0,1]. The `--q` batch
command applies the same interpolant to `profiles.dat`.

`sample_gs_many` uses FortFEM's walking locator for batches of physical field
queries, with the scalar inverse-map/first-cell behavior on faces and outside
the affine boundary polygon, including curved boundary cells.

## Reference cases

- Exact finite-radius circular quadratics: K, inverse amplitude,
  translated-axis and gauge derivatives.
- A C0 P2 fixture with gradient jumps: assembled JVP against central
  differences of separately located contours. Omitting the moving-face terms
  fails this check.
- The exact curved A10 Solov'ev problem on 48, 96 and 192 boundary nodes: the
  fitted q convergence rate must lie within 0.3 of degree 2 or 3, and off-grid
  q and toroidal-label errors must keep at least the field order. Edge
  polynomial solves and cell-location trials per contour must not grow like
  the cell count when the mesh spacing halves.
