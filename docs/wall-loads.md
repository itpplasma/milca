# Loads of wall and divertor in 3D

Monte Carlo of test particles from the magnetic axis to a triangulated wall, for tokamaks, stellarators and every divertor or limiter
([F10](prediction-roadmap.md#fusion-power-of-tokamaks-and-stellarators)). The field is a function of space
([fields and targets](edge-divertor.md)). Nested surfaces, symmetry and a separatrix are not needed.

| Module | Content |
|---|---|
| `milca_edge_orbit` | motion of one particle over a step, shared with the [thermal ions](edge-divertor.md#monte-carlo) |
| `milca_plasma_mc` | history of a particle: motion, collisions, charge, wall response, tallies |
| `milca_edge_cells` | cells for volume sources and for the exchange with the plasma |

## Motion

| State | Equation | Step |
|---|---|---|
| atom | straight line | to the next event or triangle |
| guiding centre | (8), (9) of [edge divertor](edge-divertor.md#monte-carlo) | RK4 at fixed \(\mu\) |
| ion near a wall | \(m\dot{\mathbf v}=Ze(\mathbf E+\mathbf v\times\mathbf B)\) | exact in the field at the middle of 1/64 of a gyration |

An alpha particle of 3.5 MeV gyrates with 5 cm at 5 T, more than the shadow of a tile. A guiding centre
\(\mathbf X=\mathbf x+m\,\mathbf v\times\mathbf B/(ZeB^2)\) whose ring of radius \(1.1\,\rho\) meets the wall is therefore followed as a particle, with a random gyration
angle, until it hits or its ring is clear after a full gyration. The impact has the place, energy and angle of the particle.

## Collisions

On electrons and every ion species \(b\) with a Maxwellian of density \(n_b\), temperature \(T\) and flow \(u_\parallel\), per step \(h\) with \(\mathbf u=\mathbf v-u_\parallel\mathbf b\),
\(x=u/v_b\), \(v_b^2=2T/m_b\):

\[ \Delta\mathbf v=\sum_b\frac{\Gamma_b a_b}{v_b^2}\hat{\mathbf u}\,h
+\Bigl(2h\sum_b\frac{\Gamma_bD_{\parallel b}}{v_b}\Bigr)^{1/2}n_1\hat{\mathbf u}
+\Bigl(2h\sum_b\frac{\Gamma_bD_{\perp b}}{v_b}\Bigr)^{1/2}(n_2\mathbf e_1+n_3\mathbf e_2), \tag{1} \]

\[ \Gamma_b=\frac{Z^2Z_b^2e^4n_b\ln\Lambda}{4\pi\varepsilon_0^2m^2},\qquad a_b=-\Bigl(1+\frac m{m_b}\Bigr)2G(x),\qquad D_{\parallel b}=\frac{G(x)}x,\qquad
D_{\perp b}=\frac{\operatorname{erf}x-G(x)}{2x}, \tag{2} \]

with normal deviates \(n_i\) and the Chandrasekhar function \(G\). The momentum \(-m\Delta\mathbf v\cdot\mathbf b\) and the energy that the plasma receives are summed per cell.
Impurities add the [thermal forces](edge-impurities.md#parallel-forces).

A prescribed diffusion across the field is a random step \((2Dh)^{1/2}\) in both directions perpendicular to \(\mathbf b\).

## Loads by cause

`edge_divertor --config CASE` with a group `&loads` writes for each strip of the wall and each cause the power, its standard error, the particle flux, the mean energy and
cosine at impact and the sputtered atoms (`CASE_loads.csv`, sums in `CASE_loads_summary.csv`). `test/edge_divertor_loads.nml` is an example.

| Cause | Births | Energy | Motion |
|---|---|---|---|
| neutrons | D-T reactions \(n_Dn_T\langle\sigma v\rangle\) | 14.08 MeV | straight line |
| radiation | \(n^2T^{1/2}\), and a given share uniform in a layer at the edge | given power | straight line |
| alpha particles | D-T reactions | 3.52 MeV | (1), for the time `alpha_time_s` |
| ions | layer outside of the boundary, \(e^{-d/\lambda_n}\) | Maxwellian | (1), sheath drop at the wall |
| electrons | with the ions | \(2T_e\) per charge | as the ions |

Ions and electrons together are scaled to the given power. Density and temperature of the plasma follow from their profiles over the label

\[ x=1-\frac{\langle d\rangle}{\max\langle d\rangle}, \tag{3} \]

with the distance \(d\) to the boundary of the closed region, averaged along the field line. It is constant on surfaces and in ergodic regions and needs neither nested
surfaces nor a flux function. The background is a spline of \(\ln n\) and \(\ln T\).

## Checks

`edge_divertor_loads_app`: neutrons bring 400 of 500 MW, radiation and thermal particles their given power to the closed wall, within \(10^{-4}\).

`ctest -R plasma_mc`, alpha particles of 3.52 MeV in a single-null tokamak of 2 m and 5 T:

| Check | Reference | Result |
|---|---|---|
| lost or not, 300 births | level line of the energy in \((R,Z)\) at given \(\mu\) and \(P_\varphi\), without time or drifts | all 300 agree, 63 lost |
| place of the impact | end of this line | within 0.4 mm |
| energy, \(P_\varphi\) as guiding centre | constant | \(1\times10^{-5}\), \(8\times10^{-5}\) |
| energy, \(P_\varphi\) as particle | constant | \(1\times10^{-9}\), \(3\times10^{-4}\) |
| \(P_\varphi\) of particle against guiding centre, field times 3 | falls by 9 | 8.96 |
| speed after \(0.4\,\tau_s\) | \(v^3=(v_0^3+v_c^3)e^{-3t/\tau_s}-v_c^3\) with finite \(v/v_e\) | 0.3 % |
| energy of tungsten in deuterium | \(\tfrac32T\) | \(1.508\pm0.031\) |
| sum of all ends | births | \(10^{-12}\) |
| straight lines from a point off the centre of a sphere | solid angle of each strip | \(\chi^2\) per strip 0.77 |
| label (3) on five surfaces of the flux function | one value on each | spread below 0.003 |

## Limits of the model

- Test particles: they do not change the plasma or the field.
- The change from guiding centre to particle is of second order in the Larmor radius, 0.7 % of the flux between axis and edge here.
- Radiation and neutrons end at the first surface: no reflection, scattering or volume heating.
- The share of the ions that crosses the boundary at each place is not calculated. It comes with the transport of the edge.
- A jump of \(n\) or \(T\) between profile and edge spreads over one cell of the grid.
- Yields and reflection at normal incidence.
- No finite Larmor radius in the drift between birth and wall.

## Sources

- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized Plasmas (Cambridge, 2002), Chs. 3 and 6.
- Y. Homma and A. Hatayama, J. Comput. Phys. 231, 3211 (2012), [doi](https://doi.org/10.1016/j.jcp.2011.12.037).
