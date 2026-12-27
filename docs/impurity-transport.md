# Neoclassical transport of impurities

Radial flux of trace and other impurities in tokamaks, quasi-symmetric and other stellarators from one
equation. `milca_dk_moment` is the fast form of `surface_transport` ([drift-kinetics.md](drift-kinetics.md))
with the same drives, units and `surface_fluxes`.

## Equation

For species \(a\) at speed \(v\), with the pitch \(\xi=v_\parallel/v\), the relative change \(h\) of the
Maxwellian, the monoenergetic operator \(V\) (streaming, mirror force, electric drift) and the Lorentz
operator \(L\),

\[ V h + \nu L h = s\,A + \xi\,r, \qquad r = \nu h_1 + C_1[h_1]. \tag{1} \]

\(\nu\) is the rate of deflection, \(s A\) the radial drift times the gradients, \(h_1\) the part of \(h\)
proportional to \(\xi\) and \(C_1\) the full linearised collision operator on it, which conserves the
momentum of all species together. All other Legendre degrees keep pitch-angle scattering alone.

Continuity at each speed fixes the form of the flow, with \(b=B/B_0\),

\[ h_1 = c\,b + d\,g, \qquad b^2\nabla_\parallel (g/b) = -\frac{2}{b}\,\nabla_d b, \qquad \langle b g\rangle=0,
\tag{2} \]

where \(\nabla_d b\) is the derivative of \(b\) along the radial drift. The responses to the three drives
\(s\), \(\xi b\), \(\xi g\) therefore close (1). They depend on the surface, \(\nu/v\) and
\(\omega/v\) alone, with the electric drift \(\omega=E_r/\psi'\), and are tabulated once. The unknowns
\(c, d\) of all species and speeds follow from one small linear system.

The table holds the combinations that vanish or are constant in a symmetric field. The part
\(L''\) of the radial response that is left after the Pfirsch-Schlueter and the viscous flux are taken out is
zero there. It is the only part through which \(E_r\) moves particles.

## Limits

A heavy collisional impurity of charge \(Z\) in ions of charge 1 has

\[ \Gamma_z = -D\left[n_z' - Z n_z\left(\frac{n_i'}{n_i}-\frac{1}{2}\frac{T'}{T}\right)\right], \qquad
D = \frac{m_z\nu_s T}{(Z e)^2}\,\frac{(Gq)^2}{(B_0\psi')^2}
\left[\langle g^2\rangle + \frac{\langle |\nabla\psi|^2/b^2\rangle}{(Gq)^2}\right], \tag{3} \]

\[ m_z\nu_s = \frac{4\sqrt{2\pi}}{3}\, n_i\left(\frac{Z e^2}{4\pi\varepsilon_0}\right)^2
\frac{\sqrt{m_i}\,\ln\Lambda}{T^{3/2}}. \tag{4} \]

\(G\) is the covariant toroidal field, \(\nu_s\) the drag rate. The second term in the bracket of (3) is the
classical flux. \(D\) does not depend on \(Z\), so the sum over the charge states needs the mean charge only.

| Field | Flux by \(E_r\) |
|---|---|
| axisymmetric, quasi-symmetric | zero, because \(L''=0\) and collisions conserve momentum |
| other | along \(Z e E_r\): inward for \(E_r<0\) (ion root), outward for \(E_r>0\) (electron root) |

## Checks

`ctest -R dk_moment`, deuterium with a trace of tungsten:

| Check | Reference | Result |
|---|---|---|
| \(D\), ion density gradient, temperature screening at 1 keV, \(10^{21}\) m⁻³ | (3): 1, 1, \(-1/2\) | 0.995, 0.995, \(-0.506\) |
| flux of tungsten by \(E_r\) over the flux by gradients, axisymmetric and helical | 0 | below \(10^{-3}\) |
| net charge flux over the sum of the magnitudes, axisymmetric and helical | 0 | 0.3 %, 0.1 % |
| Onsager symmetry without field symmetry | 0 | \(3\times10^{-4}\) |
| ion flux at 10 keV, \(10^{20}\) m⁻³, tokamak and rippled field | `surface_transport` | 0.96 to 1.00 |
| tungsten flux by gradients of the ions, same cases | `surface_transport` | 0.97 to 1.02 |

## Errors

**Model.** The impurity density on the surface relaxes to a Maxwellian by collisions, while (1) treats every
speed alone. This matters once the electric drift outruns the parallel diffusion,

\[ S = \frac{\omega\,\nu_s m_z}{\kappa^2 T} \gtrsim 0.3, \qquad \kappa = \iota B_0/(G+\iota I). \tag{5} \]

Tungsten flux by the ion density gradient over `surface_transport`, ripple 4 %, eight \(\omega\) per decade:

| \(T\) [keV] | \(S\) | ratio |
|---|---|---|
| 10 | 0 to 0.22 | 0.99 to 1.05 |
| 3 | 0 to 0.09 | 1.07 to 1.09 |
| 3 | 0.29 | 1.13 |
| 3 | 0.59 | 1.36 |
| 3 | 1.2 | 2.2 |
| 3 | 2.3 | 4.9 |

Main ions stay within 2 % throughout. Symmetric fields have no such limit. Beyond \(S\approx0.3\) use
`surface_transport`.

**Table.** Two \(\omega\) per decade cost 10 to 20 %, eight below 2 %.

**Speed grid.** Tungsten slows down deuterium that is as slow as itself. Five elements refined towards zero
(edges 0, 0.2, 0.7, 1.6, 3, 5) leave 0.1 % net charge flux, five equal ones 31 %.

**Rational surfaces.** (2) has no solution if the grid holds a harmonic that is constant along the field.
The status is then `MOMENT_SINGULAR`.

**Not contained.** Variation of the impurity density on the surface by rotation or by the potential
\(\Phi_1\). `surface_transport` takes a prescribed \(\Phi_1\).

## Cost

| Step | Time |
|---|---|
| table, axisymmetric surface | 0.02 s |
| table, 17 x 13 angles, 40 Legendre degrees, 1230 points, 6 cores | 16 s |
| `moment_transport` | 0.14 s |
| `moment_transport_scaled`, species of one temperature | 0.1 ms |
| `surface_transport` for comparison, axisymmetric and 17 x 13 angles | 5 s, 40 s |
