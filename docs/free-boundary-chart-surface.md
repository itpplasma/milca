# Chart-backed coupling surface

`ideal_fb_surface` builds the boundary of an ideal map. It returns a physical
`bem_surface_t`, closed oriented connectivity and the restriction from
node-fast real Fourier coefficients to continuous P2 trace nodes. Geometry and
restriction use the same counter-clockwise reference edges, the generated
chart jets and the triangle edge basis. The reference edge polynomial stays P2
or P3 when its trace is subdivided.

## Inputs and orientation

The caller supplies an admitted ideal-map chart and a counter-clockwise closed
reference chain. The optional positive `subdivisions` (default one) splits each
reference edge for the boundary-element (BEM) trace, independently of the
physical polynomial geometry and pair quadrature. The map orientation
`plasma%sigma` fixes a common permutation of physical face IDs and parameter
vertices, which keeps normals outward when a positive-orientation curve chart
replaces the negative-orientation cylindrical chart.

Validation rejects malformed trace connectivity, nonfinite coordinates and
sampled degenerate tangents. These finite checks do not prove global
embedding, reach or constant map orientation.

## Invariants

- For the signed contravariant Piola field `B = J*b/det(J)`, the outward
  physical flux equals `sigma*b.n_ref`.
- The pulled-back one-form `dphi` has full-turn period `2*pi`, without a
  field-period rescaling.
- Real Fourier modes are constant, cosine and sine at integer multiples of
  `nfp*phi` and introduce no extra full-turn factor.

The `ideal_fb_chart_surface_*` tests check the restriction against an
independent Lagrange/Fourier evaluation, surface tangents against finite
differences and outward normals against the pulled-back conormal, on the
circular axis, the closed toroidal helix and the cylindrical chart at P2 and P3.
They are numerical operator oracles, not error bounds or an equilibrium
certificate.

## Steklov form

`ideal_fb_use_bem3d` uses the same constructor. With the cylindrical chart it
calls the FortFEM rotated-sector assembly, one sector per toroidal strip, and
forms the per-harmonic Steklov form. Other charts use the all-pairs assembly.
The full-turn exterior energy is divided by `nfp` exactly once.
`ideal_fb_chart_surface_circulant` compares sector and all-pairs Steklov forms
on a fat torus with 6 strips and rejects a helical surface declared as rotated
sectors.

## Units

Geometry is in metres. The dimensionless restriction preserves the magnetic
scalar potential in tesla metres. The full-surface Dirichlet-to-Neumann (DtN)
matrix is in metres, its normal-flux load in tesla square metres, and the
energy in joules for SI `mu0`.
