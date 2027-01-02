# Neutron load of the first wall

The power of 14 MeV neutrons per area of the first wall sets the lifetime of the blanket. The model gives this load on any wall around any nested
equilibrium, tokamak or stellarator, for neutrons that have not collided, with derivatives in the profiles and in the distance of the wall.

`neutron_load` ([input](../doc/user/mhd/neutron-load.md)) is the program, `milca_neutron_load` the module.

## Equations

$S$ is the number of D-T reactions per volume and time, $n_D$, $n_T$ the densities, $T$ the ion temperature and $\langle\sigma v\rangle$ the reactivity
of Bosch and Hale [1]:

$$S(\rho) = n_D n_T \langle\sigma v\rangle(T), \qquad \rho = \sqrt{\text{normalised toroidal flux}}. \tag{1}$$

The angular flux $\psi(\mathbf x, \boldsymbol\Omega)$ of neutrons obeys the transport equation

$$\boldsymbol\Omega\cdot\nabla\psi + \Sigma_t\psi = \int\Sigma_s\psi\,d\Omega'dE' + \frac{S}{4\pi},\qquad \psi = 0 \text{ inward at the wall}.$$

- $\Sigma_t = \Sigma_s = 0$ inside of the wall: the mean free path in the plasma is about 1e8 m.
- Nothing returns from the wall. This drops the scattered neutrons, which are counted [below](#comparison-with-monte-carlo).
- Isotropic emission at $E_n = 14.07$ MeV of 17.59 MeV per reaction, as in the [power ledger](power-ledger.md). Thermal motion spreads the energy by 2 % (standard deviation at 20 keV). Beams that drive reactions are not included.

What remains is the integral along straight lines. A wall cell with centre $\mathbf c$ and unit normal $\mathbf n$ receives

$$q(\mathbf c) = E_n\int S\,V\,k\,d^3x,\qquad k(\mathbf c, \mathbf x) = \frac{\max(0, \mathbf n\cdot(\mathbf c - \mathbf x))}{4\pi|\mathbf c - \mathbf x|^3}, \tag{2}$$

with $V = 1$ if the line from $\mathbf x$ to $\mathbf c$ misses the wall and 0 otherwise. A quadrilateral cell with the corners $\mathbf x_1$ to $\mathbf x_4$ has the area vector

$$\mathbf A = \tfrac12(\mathbf x_3 - \mathbf x_1)\times(\mathbf x_4 - \mathbf x_2), \tag{3}$$

which depends on its edge alone, so that the sum of $\mathbf A$ over a closed wall is zero.

**Quadrature.** Gauss nodes $\rho_k$ with weights $w_k$, equidistant $\theta_i$ and $\zeta_j$ around the whole torus and the Jacobian $J$ of the flux chart give

$$q_p = E_n\sum_k K_{pk}\,S(\rho_k), \qquad K_{pk} = w_k\sum_{ij} g_{ij}, \tag{4}$$

$$g_{ij} = J_{ijk}\,\Delta\theta\Delta\zeta\,V\,k(\mathbf c_p, \mathbf x_{ijk}). \tag{5}$$

$K$ depends on the geometry alone. New profiles cost a product of a matrix and a vector.

**Shadows.** The wall is a set of triangles. $V$ is found by intersection of the line of sight with all of them, so a concave wall is included.
Between two neighbours $\mathbf s$ (seen) and $\mathbf h$ (hidden) in $\zeta$ the shadow of a wall edge through $\mathbf p$ along $\mathbf y$ starts at the share

$$\sigma = \frac{(\mathbf s - \mathbf c)\cdot\mathbf m}{(\mathbf s - \mathbf h)\cdot\mathbf m},\qquad \mathbf m = (\mathbf p - \mathbf c)\times\mathbf y, \tag{6}$$

of the way, where $\mathbf c$, the edge and the source lie in one plane. The interval contributes the integral of the line from $g_s$ to $g_h$ up to $\sigma$,

$$\sigma g_s + \tfrac12\sigma^2(g_h - g_s). \tag{7}$$

(2), (3), (6), (7) and their derivatives are generated from `gen/gen_neutron_load.f90`, which also proves $\nabla\cdot(\mathbf r/r^3) = 0$, that (6) lies in the plane, and that (3) needs the edge alone.

**Symmetry.** With $N$ field periods only one period of the wall is evaluated, with stellarator symmetry one half of it. In an axisymmetric torus every plane is a
period, which removes one angle. The reduced and the full calculation agree to 7e-16.

**Damage.** Steel receives $D$ displacements per atom at a load of 1 MW/m² for one year. The program uses 8 and prints the range 7 to 12.7: 7 to 9 for four
European blankets [2], 8.6 for Stellaris [3], both as in `knowledge/sources.nml`, and 200 displacements at 15.7 MW a/m² in ARIES-CS [4].

**Derivatives.** $\partial q/\partial\ln n = 2q$ and $\partial q/\partial\ln T = E_n K\,S\,\partial\ln\langle\sigma v\rangle/\partial\ln T$ are exact, per knot of the profile too. The derivative
in the distance moves the corners of the wall along the normal of the plasma edge and includes the motion of $\sigma$. The discrete load has kinks of 1e-5 of
its value where a shadow passes from one triangle edge to the next.

## Limits

| Case | Load for one neutron per second | Deviation of the program |
|---|---|---|
| point at the distance $e$ from the centre of a sphere of radius $a$ | (8) | 8e-3 at most, 3200 cells |
| shell in a sphere | $1/(4\pi a^2)$ | 3e-3 |
| line in a cylinder, uniform source in a cylinder | $1/(2\pi a)$ per length | 1.9e-2 and 2.0e-2 at $R/a = 50$, 2.9e-2 and 3.1e-2 at 25 |
| thin ring in a circular torus | (9) | 5e-3 at most |
| any closed wall | (10) | 8e-4 tokamak, 3e-4 helical wall |

With the polar angle $\vartheta$ from the direction of the point, (2) at $\mathbf c = a\mathbf n$ is

$$q = \frac{a - e\cos\vartheta}{4\pi(a^2 + e^2 - 2ae\cos\vartheta)^{3/2}}. \tag{8}$$

Its average over the sphere is $1/(4\pi a^2)$ for every $e < a$. This is the shell, by reciprocity. The line in a cylinder is the integral of
$a/(4\pi(a^2 + z^2)^{3/2})$ over $z$. A uniform source is a set of coaxial shells, which load the cylinder equally by symmetry and conservation. The bend of the
torus hides the far part of a ring and changes both by about $(a/R)\ln(R/a)$.

For a ring of radius $R$ in a torus of radii $R$ and $a$ the visible arc $|\phi| < \phi_*$ gives

$$q(\vartheta) = \frac1{\pi}\int_0^{\phi_*}k\,d\phi,\qquad \phi_*(0) = \arccos\frac{R-a}{R+a} + \arccos\frac{R-a}{R}. \tag{9}$$

Without shadows the outboard load is up to 8.5 % too high at $R/a = 3$.

The divergence of $\mathbf r/r^3$ vanishes, so every neutron that is born reaches a closed wall once:

$$\sum_p q_p A_p = E_n\int S\,d^3x. \tag{10}$$

Without shadows the sum is 3 to 7 % too high for a tokamak and 5 to 6 % for the helical wall. The integral on the right agrees within 5e-3 with the volumes of
`milca_profile_geometry` times the reaction rate from the cross section [1] integrated over a Maxwellian, the source of the fusion power model.

## Comparison with Monte Carlo

The flights of the [particle Monte Carlo](wall-loads.md) start at random places of the source (1e6 neutrons) and end at the first triangle. On a concave helical
wall of 384 cells they agree with (2) within the statistical error of 2.9 % per cell, $\chi^2 = 1.04$ per cell, and the sum of the wall within 3e-3
(`neutron_load_flights`).

OpenMC 0.16.0 [5] followed 1e7 neutrons in the same triangulated walls, with positions sampled from the Fourier coefficients of the equilibrium.

| | DEMO-like tokamak, 2037 MW | ARIES-CS, 2355 MW, wall at 0.3 m |
|---|---|---|
| patches | 56 | 48 |
| largest load, MILCA / OpenMC [MW/m²] | 1.377 / 1.375 ± 0.002 | 3.877 / 3.866 ± 0.004 |
| smallest | 0.523 / 0.522 | 0.338 / 0.344 |
| mean | 1.0381 / 1.0380 | 2.3092 / 2.3073 |
| ratio on the patches: median, range | 1.000, 0.991 to 1.010 | 1.001, 0.984 to 1.006 |
| standard deviation of the ratio, statistics of OpenMC | 0.4 %, 0.3 % | 0.4 %, 0.2 % |

With 0.8 m of a Pb-Li and iron mixture behind the wall of the tokamak the energy current into the wall is 1.21 times the uncollided one, 1.16 to 1.41
on the panels. The scattered part is largest where the direct load is smallest. The published loads and the factors $D$ refer to the uncollided load.

## Published reactor designs

| Design | Largest load, model / published [MW/m²] | Ratio | Mean | Smallest |
|---|---|---|---|---|
| EU-DEMO, outboard panels [6], MCNP | 1.39 / 1.30 | 1.07 | 1.04 / not given | |
| EU-DEMO, inboard panels | 1.16 / 1.11 | 1.04 | | |
| ARIES-CS, wall at 0.05 m [4], MCNPX | 4.63 / 5.3 | 0.87 | 2.54 / not given | 0.09 / 0.32 |
| ARIES-CS, wall at 0.30 m | 4.06 / 4.4 | 0.92 | 2.31 / not given | 0.14 / 0.42 |
| HELIAS-5, wall at 0.30 m [6], integral without shadows | 1.61 / 1.9 | 0.84 | 1.11 / 1.1 | 0.28 / 0.3 |

Largest load: median ratio 0.92, range 0.84 to 1.07, standard deviation 0.10, which the program prints as the model error. OpenMC excludes the transport as
its cause. The inputs differ:

- DEMO: wall and plasma edge read from the figure (0.01 m), own flux surfaces. The poloidal coordinate of the published load does not fit the published wall
  contour, so only the extrema compare. The panels of MCNP are wider than the cells here.
- ARIES-CS: plasma edge, pressure and net current of the N3ARE input of this repository, emission read from a figure. The published largest value is a
  maximum over noisy segments of 7.5° and 0.4 m. On such segments the model has 4.53 and 3.99. The smallest load disagrees by a factor 2.5 to 3, unexplained.
- HELIAS-5: shape of W7-X surfaces scaled to the published radii, not the design itself. With the W7-X edge shape the largest load is 1.39 MW/m².

These are comparisons between calculations. **No measurement of the wall load of a reactor exists.** For the magnitude of (1), D-T discharges of JET above 20 MW of heating
agree with TRANSP, which uses the same reactivity [1], while discharges at low power have 40 % fewer neutrons than calculated. The uncertainty of the profiles alone gives
25 % [7]. Grade C, one device, neutrons in large part from beams. A measured shape of the emission was not found in open, readable form.

## Errors

| Part | Size | Source |
|---|---|---|
| numerical | 1 % to 3 % of the peak in a stellarator, 0.2 % in a tokamak with the default points | difference from half the points in every direction, or the defect of (10) if larger |
| input | from `errors` through the derivatives | user |
| model | 10 % of the peak, a factor of about 2 for the smallest load | scatter of the published designs |
| damage | −12 % to +59 % | published blankets |

Tokamak: 0.6 s. Stellarator: 8 to 13 s with the points of the examples.

## Range of validity

- First wall load for the lifetime and for the choice of wall shape. Heating, tritium breeding and damage behind the wall need a transport code.
- Distance of the wall above about the spacing of the source points, else the numerical error grows and the program prints it.
- Maxwellian D-T plasmas. Reactions of beams and D-D neutrons are missing.
- The damage factor belongs to one blanket and neutron spectrum. It is not constant along the wall, because the scattered part is not.

## Open points

- The published load maps of ARIES-CS and HELIAS-5 on their own geometry files.
- An emission profile measured by neutron cameras in a D-T plasma with published numbers.
- Walls from OBJ files have no derivative in their position.

## References

1. H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992), [doi](https://doi.org/10.1088/0029-5515/32/4/I07), coefficients as in `gen/gen_fusion_reactivity.f90`.
2. U. Fischer et al., Fusion Eng. Des. 109-111, 1458 (2016), [doi](https://doi.org/10.1016/j.fusengdes.2015.11.051).
3. J. Lion et al., Fusion Eng. Des. 214, 114868 (2025), [doi](https://doi.org/10.1016/j.fusengdes.2025.114868).
4. L. El-Guebaly et al., report UWFDM-1322, University of Wisconsin (2007), [pdf](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1322.pdf).
5. OpenMC, MIT licence, [repository](https://github.com/openmc-dev/openmc), cross sections FENDL-3.1d.
6. J. Lion, F. Warmer and H. Wang, Nucl. Fusion 62, 076040 (2022), [doi](https://doi.org/10.1088/1741-4326/ac6a67), CC BY 4.0, table 1 and figure 3.
7. Ž. Štancar et al., Nucl. Fusion 63, 126058 (2023), [doi](https://doi.org/10.1088/1741-4326/ad0310).

Scripts and tables: [benchmarks/neutron-load](../benchmarks/neutron-load/README.md).
