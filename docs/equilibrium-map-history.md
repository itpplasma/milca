# Direct and inverse equilibrium maps in stellarator design

Question: stellarator optimisation is done with inverse equilibrium maps.
Is that a consequence of 1980s hardware, of Boozer coordinates, or of the
formulation? And what follows for CEMV, the direct map of MILCA
([flux-map.md](flux-map.md))?

## Maps

Flux coordinates (s, θ, ζ), with s the normalised toroidal flux and
ρ = √s, and cylindrical coordinates (R, φ, Z). With nested surfaces both
maps describe stationary points of the ideal energy (Kruskal and Kulsrud
1958),

    W = ∫_Ω (|B|²/2 − p(s)) dV,                                          (1)

and differ in their unknowns:

    inverse: X(s, θ, ζ) = (R, Z)           VMEC, GVEC, DESC                (2)
    direct:  u(R, φ, Z) = (x, y),  s = x² + y²,  u: Ω → unit disc   CEMV   (3)

VMEC and GVEC minimise (1), DESC collocates the force balance. MILCA solves
both directions: (2) as its Lagrangian map, (3) as CEMV. In (2) the
poloidal angle θ is a free label fixed by a gauge condition. In (3) the
angle of u is the straight-field-line angle θ*, and the only gauge left is
θ* → θ* + k(s) ([audit](equilibrium-lane-audit.md)).

## History

| Year | Work | Representation and role |
|---|---|---|
| 1978 | Bauer, Betancourt and Garabedian | computational method for 3D equilibria (BETA) |
| 1980 | DeLucia, Jardin and Todd | inverse tokamak equilibrium by an iterative metric method |
| 1981 | Chodura and Schlüter | 3D code for equilibrium and stability |
| 1981 | Boozer, rational surfaces | pressure gradient at rational surfaces set by the resonant Fourier component of 1/B² |
| 1983 | Boozer, isomorphic equilibria | equilibria with equal field strength in Boozer coordinates have identical drift orbits and transport |
| 1983 | Hirshman and Whitson (VMEC) | inverse map (2), Fourier moments in θ and ζ, ODEs in ρ, steepest descent on a positive energy, renormalisation parameter λ for straight field lines |
| 1986 | Hirshman, van Rij and Merkel | VMEC free boundary with a spectral Green's function |
| 1986 | Reiman and Greenside (PIES) | field with islands and stochastic regions |
| 1988 | Nührenberg and Zille | first quasi-helically symmetric stellarator |
| 1989 | Harafuji, Hayashi and Sato (HINT) | 3D equilibria in helical systems |
| 1990 | W7-AS (Sapper and Renner) | "broadly optimised": improved equilibrium, lower neoclassical losses, net-current-free plasma, modular coils |
| 1990 | W7-X (Beidler et al.) | Helias configuration chosen for confinement and stability, five field periods, modular coils |
| 1991 | Garren and Boozer | exact quasi-helical symmetry does not exist, approximations do |
| 1992 | Grieger et al. | W7-AS demonstrated improved equilibrium and modular coils, W7-X is to demonstrate optimisation |
| 2001 | Spong et al. | compact drift-optimised stellarators (NCSX and QPS line) |
| 2002 | Hudson, Monticello, Reiman and Boozer | NCSX: coils adjusted at each PIES iteration to cancel resonant fields, islands suppressed in a free-boundary equilibrium |
| 2011 | SIESTA | scalable iterative equilibrium solver |
| 2012 | SPEC | multi-region relaxed equilibria |
| 2017 | Gates et al. | review: since the 1980s the equilibrium is designed first, the coils second. Neoclassical and ideal-MHD optimisation in STELLOPT |
| 2019 | Landreman, Sengupta and Plunk | near-axis expansion: quasi-symmetric shapes constructed directly |
| 2020 | DESC (Dudt and Kolemen) | inverse map, Fourier–Zernike basis, force balance collocated in real space, Newton |
| 2021 | SIMSOPT | optimisation framework with plasma and coil objectives |
| 2021 | Henneberg, Hudson, Pfefferlé and Helander | combined plasma–coil optimisation, four categories from fixed to free boundary |
| 2022 | Landreman and Paul | precise QA and QH, symmetry-breaking modes of order 50 µT at 1 T, aspect ratio 6 |
| 2022 | Giuliani, Wechsung, Stadler, Cerfon and Landreman | vacuum surfaces in Boozer coordinates computed from the coil field, adjoint coil optimisation |
| 2022 | Wechsung et al. | precise quasi-symmetry from coils of moderate complexity |
| 2023 | Jorge et al. | single stage: fixed-boundary equilibrium plus a quadratic-flux coil penalty |

From the record:

- Since Boozer (1983) drift orbits and transport are known to depend on |B|
  in Boozer coordinates. Optimisation targets therefore live on flux
  surfaces (Gates et al. 2017).
- VMEC (1983) predates the W7-X design papers (1990, 1992). Its abstract
  argues for efficiency, a spectral moment representation with monotone
  descent, and does not mention optimisation.

Our reading, not taken from the sources: the inverse map suits a design
loop for two reasons that hold on any hardware, and a third that concerns
the solver.

1. The plasma boundary X(1, θ, ζ) is Dirichlet data of (2). Its Fourier
   coefficients serve directly as design variables.
2. Every target is a surface quantity: the |B| spectrum in Boozer
   coordinates, field-line integrals, stability on surfaces. Map (2) gives
   each surface with its derivatives, and the Boozer angle follows by a
   Fourier transform. Boozer coordinates thus favour flux coordinates as
   output, not the inverse map as such.
3. VMEC's descent assembles no Hessian. Its memory is of order
   ns · mpol · ntor times a few arrays, with ns the number of surfaces. A
   Newton step on a 3D mesh needs a factorised Hessian, orders of magnitude
   larger. This concerns the solver, not the direction of the map: DESC is
   inverse with Newton, CEMV direct with Newton.

A direct field without labels yields flux coordinates only after field-line
tracing. In (3) s and θ* are fields, so a surface point needs one Newton
inversion of u instead.

## Consequences for CEMV

Terms from [flux-map.md](flux-map.md): the O-grid discretisation uses
splines on a disc mesh of the section times a trigonometric basis in φ.
The spline-Fourier discretisation carries u on a chart q(ρ, θ, φ) = (R, Z),
B-splines in ρ times Fourier modes, whose outermost radial coefficients
are the boundary ([spline-fourier-map.md](spline-fourier-map.md)). Locking:
B_φ = τ(s) det ∇u with τ = Φ′/π, so a strong toroidal field makes the
energy nearly incompressible in u and a poor discrete space pays with an
error of the poloidal field that grows with B_φ/B_pol.

| | CEMV, direct map (3) | Inverse map (2) |
|---|---|---|
| Boundary as design variable | O-grid: fixed domain. Spline-Fourier: boundary coefficients of the chart are unknowns | Dirichlet data |
| Surface targets | one Newton inversion of u per point, curvature from second derivatives of u | X(s, θ, ζ) and its derivatives directly |
| Straight-field-line angle | θ* = arg u, no solve | an extra unknown (λ in VMEC) |
| Laboratory-frame quantities (diagnostics, coils, exterior) | evaluated at given points | each point needs an inversion of X |
| Energy density | polynomial in u and ∇u | divides by the Jacobian |
| Guide field | locking on the O-grid, cured in 2D by a projection, unresolved in 3D | the free relabelling of θ gives the Jacobian room, no locking reported |
| Single stage | spline-Fourier free boundary exists | free-boundary VMEC, or fixed boundary plus coil penalty |

Measured in MILCA (pull requests below). Decks: QA of Landreman and Paul
(edge ι ≈ 0.42, aspect ratio 6), QH, li383 (NCSX-like) and a CTH-like deck
from VMEC++. Spline-Fourier levels L1 to L4 and REF have (elements, degree,
m, n) = (8, 3, 6, 6), (12, 3, 8, 7), (16, 4, 10, 8), (24, 4, 12, 10) and
(32, 5, 14, 12).

| Case | CEMV discretisation | Result |
|---|---|---|
| QA, li383, CTH-like | O-grid | s = 0.5 surface 0.015, 0.31 and 0.35 mm from the finest of a VMEC++ ladder whose own coarsest and finest levels differ by 0.019, 1.20 and 0.53 mm |
| QA, REF | spline-Fourier | W equal to MILCA's inverse map on the same basis to 10⁻¹⁵, s = 0.5 surface to 0.06 µm (QH: 2 · 10⁻¹³ and 5 µm) |
| QA, L1 | spline-Fourier | W within 3.1 · 10⁻¹⁰ of GVEC at its level L1, axis within 2 µm |
| li383, W7-X, L4 | spline-Fourier | VMEC++, GVEC and both MILCA directions do not agree with each other |
| CTH-like, L1, free boundary | spline-Fourier | boundary within 0.54 mm and W within 8 · 10⁻⁶ of MILCA's inverse map |
| QA and others, force residual | O-grid | above VMEC++, growing with the guide field at fixed B error, not converging for s > 0.9 on QA |

On the QA deck B_φ/B_pol ≈ R/(ι a) ≈ 14, R and a the major and minor
radius. At this one guide field the spline-Fourier CEMV agrees with the
inverse map on the same basis to 10⁻¹⁵ in W. Locking therefore does not
limit the energy there.

## Open

- Force residual J × B − ∇p of the spline-Fourier CEMV against the guide
  field (B_φ/B_pol from 1 to 30) and for s > 0.9.
- Cost at matched accuracy against VMEC++ on QA, QH, li383 and W7-X (P1 of
  the [roadmap](equilibrium-roadmap.md)).
- Cost and accuracy of surface targets (Boozer spectrum, effective ripple)
  through the inversion of u.
- Not read in a primary source here: the code chain of the W7-X and NCSX
  optimisations and the representations of the early direct codes
  (Chodura and Schlüter, PIES, HINT).

## Sources

- M. D. Kruskal and R. M. Kulsrud, Phys. Fluids 1, 265 (1958).
- F. Bauer, O. Betancourt and P. Garabedian, *A Computational Method in
  Plasma Physics* (Springer 1978), [doi:10.1007/978-3-642-85470-5](https://doi.org/10.1007/978-3-642-85470-5).
- J. DeLucia, S. C. Jardin and A. M. M. Todd, J. Comput. Phys. 37, 183 (1980),
  [doi:10.1016/0021-9991(80)90020-0](https://doi.org/10.1016/0021-9991(80)90020-0).
- R. Chodura and A. Schlüter, J. Comput. Phys. 41, 68 (1981),
  [doi:10.1016/0021-9991(81)90080-2](https://doi.org/10.1016/0021-9991(81)90080-2).
- A. H. Boozer, Phys. Fluids 24, 1999 (1981),
  [doi:10.1063/1.863297](https://doi.org/10.1063/1.863297), and Phys. Fluids
  26, 496 (1983), [doi:10.1063/1.864166](https://doi.org/10.1063/1.864166).
- S. P. Hirshman and J. C. Whitson, Phys. Fluids 26, 3553 (1983),
  [doi:10.1063/1.864116](https://doi.org/10.1063/1.864116).
- S. P. Hirshman, W. I. van Rij and P. Merkel, Comput. Phys. Commun. 43, 143
  (1986), [doi:10.1016/0010-4655(86)90058-5](https://doi.org/10.1016/0010-4655(86)90058-5).
- A. H. Reiman and H. S. Greenside, Comput. Phys. Commun. 43, 157 (1986),
  [doi:10.1016/0010-4655(86)90059-7](https://doi.org/10.1016/0010-4655(86)90059-7).
- J. Nührenberg and R. Zille, Phys. Lett. A 129, 113 (1988),
  [doi:10.1016/0375-9601(88)90080-1](https://doi.org/10.1016/0375-9601(88)90080-1).
- K. Harafuji, T. Hayashi and T. Sato, J. Comput. Phys. 81, 169 (1989),
  [doi:10.1016/0021-9991(89)90069-7](https://doi.org/10.1016/0021-9991(89)90069-7).
- J. Sapper and H. Renner, Fusion Technol. 17, 62 (1990),
  [doi:10.13182/FST90-A29171](https://doi.org/10.13182/FST90-A29171).
- C. D. Beidler et al., Fusion Technol. 17, 148 (1990),
  [doi:10.13182/FST90-A29178](https://doi.org/10.13182/FST90-A29178).
- D. A. Garren and A. H. Boozer, Phys. Fluids B 3, 2822 (1991),
  [doi:10.1063/1.859916](https://doi.org/10.1063/1.859916).
- G. Grieger et al., Phys. Fluids B 4,
  2081 (1992), [doi:10.1063/1.860481](https://doi.org/10.1063/1.860481).
- D. A. Spong et al., Nucl. Fusion 41, 711 (2001),
  [doi:10.1088/0029-5515/41/6/305](https://doi.org/10.1088/0029-5515/41/6/305).
- S. R. Hudson, D. A. Monticello, A. H. Reiman and A. H. Boozer, Phys. Rev.
  Lett. 89, 275003 (2002), [doi:10.1103/PhysRevLett.89.275003](https://doi.org/10.1103/PhysRevLett.89.275003).
- S. P. Hirshman, R. Sanchez and C. R. Cook, Phys. Plasmas 18, 062504 (2011),
  [doi:10.1063/1.3597155](https://doi.org/10.1063/1.3597155).
- S. R. Hudson, R. L. Dewar, G. Dennis and M. J. Hole, Phys. Plasmas 19,
  112502 (2012), [doi:10.1063/1.4765691](https://doi.org/10.1063/1.4765691).
- D. A. Gates et al., Nucl. Fusion 57, 126064 (2017),
  [doi:10.1088/1741-4326/aa8ba0](https://doi.org/10.1088/1741-4326/aa8ba0).
- M. Landreman, S. Sengupta and G. G. Plunk, J. Plasma Phys. 85 (2019),
  [doi:10.1017/S0022377818001344](https://doi.org/10.1017/S0022377818001344).
- D. W. Dudt and E. Kolemen, Phys. Plasmas 27, 102513 (2020),
  [doi:10.1063/5.0020743](https://doi.org/10.1063/5.0020743).
- M. Landreman et al., J. Open Source Softw. 6, 3525 (2021),
  [doi:10.21105/joss.03525](https://doi.org/10.21105/joss.03525).
- S. A. Henneberg, S. R. Hudson, D. Pfefferlé and P. Helander, J. Plasma
  Phys. 87 (2021), [doi:10.1017/S0022377821000271](https://doi.org/10.1017/S0022377821000271).
- M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
  [doi:10.1103/PhysRevLett.128.035001](https://doi.org/10.1103/PhysRevLett.128.035001).
- A. Giuliani, F. Wechsung, G. Stadler, A. Cerfon and M. Landreman, J. Plasma
  Phys. 88, 905880401 (2022), [doi:10.1017/S0022377822000563](https://doi.org/10.1017/S0022377822000563).
- F. Wechsung, M. Landreman, A. Giuliani, A. Cerfon and G. Stadler, Proc.
  Natl. Acad. Sci. 119, e2202084119 (2022),
  [doi:10.1073/pnas.2202084119](https://doi.org/10.1073/pnas.2202084119).
- R. Jorge, A. Goodman, M. Landreman, J. Rodrigues and F. Wechsung, Plasma
  Phys. Control. Fusion 65, 074003 (2023),
  [doi:10.1088/1361-6587/acd957](https://doi.org/10.1088/1361-6587/acd957).

Read for this page: the full text of Gates et al. 2017, the abstracts of the
other works, and the bibliographic data of the books and of the papers
without an abstract. MILCA results: pull requests
[#475](https://github.com/itpplasma/milca/pull/475),
[#507](https://github.com/itpplasma/milca/pull/507) and
[#526](https://github.com/itpplasma/milca/pull/526).
