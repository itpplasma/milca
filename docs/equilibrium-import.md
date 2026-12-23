# Foreign fixed-boundary equilibrium inputs

`milca_import [--format auto|gvec|desc|spectre|vmec|wout] INPUT NAMELIST`
writes the `nested_input` namelist of
[nested_equilibrium](nested-equilibrium-input.md) for an input of another
equilibrium code. Exit status 0 means the namelist is written, 3 that the
input is read but describes physics `nested_equilibrium` does not model (the
reason goes to stderr), 1 that the input cannot be read. Notes on the
conversion and its errors follow the namelist group in the written file.

Solved equilibria need no conversion for the stability programs: `mhd_stability` reads VMEC wout files,
TERPSICHORE's fort.18 and GVEC states ([user guide](../doc/user/mhd/stability.md#equilibrium)).

## Conventions

Every reader produces one intermediate form, the convention of VMEC:

    R = sum_{m,n} rbc(n,m) cos(m t - n N phi) + rbs(n,m) sin(m t - n N phi),      (1)

likewise Z with zbc, zbs, where phi is the cylindrical angle counterclockwise
seen from above, N the number of field periods and t a poloidal angle of
either orientation. iota is measured in (t, phi), the enclosed toroidal
current I_V has the sign of VMEC's CURTOR, and the toroidal flux Phi keeps its
sign. `nested_equilibrium` wants t counterclockwise in (R, Z), Phi > 0 and
its own current I, so the last step is

    A = (1/2) oint (R dZ - Z dR) at phi = 0,  and t -> -t if A < 0,              (2)
    t -> -t:  (n, m) -> (-n, m) for m > 0,  rbs, zbs -> -rbs, -zbs,  iota -> -iota,   (3)
    Phi -> |Phi|,  I = -sign(Phi) I_V.                                             (4)

A VMEC `&INDATA` boundary is read as VMEC's `readin.f` reads it: only
0 <= m <= MPOL - 1 and |n| <= NTOR enter (defaults MPOL = 6, NTOR = 0), in
free boundary further m <= MFILTER_FBDY when it exceeds 1 and
|n| <= NFILTER_FBDY when it is positive. Listed coefficients outside that range
are ignored with a note, as VMEC, VMEC++ and DESC ignore them. A list
`RBC(n,m) = a, b, ...` fills RBC(n,m), RBC(n+1,m), ... as a Fortran namelist
does, the obsolete RAXIS and ZAXIS replace RAXIS_CC and ZAXIS_CS where nonzero,
the axis keeps n <= NTOR, and array sections such as `RBC(0:1,1)` are refused.
The `mpol` of `nested_input` is the largest m kept, one below VMEC's MPOL.

The current keeps its sign under (3) because it is physical. The kept modes
are the smallest mpol and ntor whose dropped modes sum to at most half the
geometry tolerance each, 1e-6 of the minor radius, and modes below 1e-12 of it go too. The sum
of the dropped |c| bounds the displacement of the boundary, so the decay of
the spectrum sets the resolution. A boundary needing m > 64 or |n| > 256, the
storage of `nested_input`, is refused.

A profile is a power series in s, the normalised toroidal flux, or a
piecewise cubic Hermite profile. Several Hermite profiles share the union of
their knots, which leaves each unchanged.

## Formats

| Source | Read | Boundary | Profiles |
|---|---|---|---|
| GVEC parameter file (INI, TOML, YAML), hmap 1 | X1_b_*, X2_b_* within X?_mn_max and X?_sin_cos, plus X?pert_b_* when boundary_perturb | (5) | polynomial exact, interpolation as the not-a-knot spline exact, B-spline of degree <= 3 exact, higher on 257 added knots, error noted |
| GVEC, boundary from file | boundary/X, Y on (t_i, zeta_j), projected on m <= m_max, abs(n) <= n_max | (5) | as above |
| GVEC whichInitEquilibrium = 1 | the VMEC wout file it names | as wout | as wout |
| GVEC hmap 20 (Frenet), 21 (G-frame) | axis and frame, the G-frame from axis/xyz, Nxyz, Bxyz | (6) | as above, with the factor s_zeta |
| VMEC wout | rmnc, zmns (rmns, zmnc) of the last surface | direct | iotaf, presf as the not-a-knot spline on the uniform s grid, as GVEC builds them |
| VMEC &INDATA | RBC ... ZBS, NCURR, AM, AI, AC, CURTOR | direct | power_series only, exact |
| VMEC &VSEQ | its last EXTENSION | as INDATA | as INDATA |
| DESC text input | R1, Z1 on G_m(t) G_n(N phi), p, i, c in powers of rho | grid fit (6) | even powers of rho exact, odd ones on 257 knots, error noted |
| SPECTRE TOML, igeometry 3 | physics.rbc ... keyed (m, n), tflux, iota, ivolume, isurf | direct, then (2) | lconstraint 1: iota, 3: enclosed current, not-a-knot spline through the interface values |

GVEC maps (X1, X2, zeta) to x = (X1 cos zeta, -X1 sin zeta, X2) for hmap 1,
so phi = -zeta and

    rbc(-n, m) = X1_b_cos(m; n),  zbs(-n, m) = X2_b_sin(m; n),
    iota_V = -iota_G,  Phi_V = -Phi_G,  I_V = -I_G,                                (5)

the flips of GVEC's own `flip_parameters_zeta`. For hmap 20 and 21 the
surface x(t, zeta) = X0(zeta) + X1 N(zeta) + X2 B(zeta) is cut by the planes
phi = phi_j: on each line t = t_i, zeta(phi) is found by regula falsi on a
table of phi(zeta), and

    R(t_i, phi_j), Z(t_i, phi_j)  ->  (1) by a discrete Fourier fit,               (6)

starting from m <= 2 m_max + 8 and |n| <= 16 on a grid of twice that
resolution. m and n double while the upper half of their spectrum holds more
than a quarter of the geometry tolerance. iota, Phi and I take the factor
s_zeta = sign(dphi/dzeta). The surface is admitted only if phi is monotone in
zeta on every line t = t_i and turns once, which excludes knots. The largest
distance between the fit and the cut at the midpoints of the fit grid is
noted. DESC's product basis is evaluated on a grid and fitted
by (6) without a cut. Its current is c = signgs I_V with signgs = -1 for a
counterclockwise boundary (DESC's VMEC reader).

## Refused inputs

GVEC hmap 3 (a straight periodic cylinder) and hmap 10 (a knot), G-frame axes
winding more than once, boundaries whose spectrum over phi is not resolved
within m <= 128, |n| <= 512 or needs more than the storage, SPECTRE slab or cylinder geometry,
free boundary, a stepped pressure (not C1) or lconstraint other than 1 and 3,
VMEC free-boundary decks (LFREEB true with an MGRID_FILE), VMEC profile types
other than power_series, and VMEX &MIRROR (an open mirror). A strongly
helical axis makes the surface nearly tangent to the phi planes, so its
spectrum over phi decays only beyond m = 128 and |n| of a few hundred, and
the memory of `nested_equilibrium` grows like map_ntor^2
([input page](nested-equilibrium-input.md)).

## Open

- VMEC profile types other than power_series are converted by the benchmark
  converter, not here.
- SPECTRE's relaxed volumes are replaced by one nested ideal state whose
  profile between interfaces is a model choice, not an error estimate.

## Sources

- GVEC documentation ("Coordinate conventions", parameter list) and source
  (`src/hmap`, `src/vmec/vmec.F90`, `python/gvec/util/geometry.py`),
  [itpplasma/gvec](https://github.com/itpplasma/gvec), MIT licence.
- DESC `desc/input_reader.py`,
  [itpplasma/DESC](https://github.com/itpplasma/DESC), MIT licence.
- SPECTRE `spectre/converters/vmec_helpers.py` and `tests/compare` inputs,
  [krystophny/spectre](https://gitlab.com/krystophny/spectre), MIT licence.
- S. P. Hirshman and J. C. Whitson, Phys. Fluids 26, 3553 (1983), the DSHAPE
  case.
