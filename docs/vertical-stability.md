# Vertical instability with walls and coils

A vertically elongated plasma moves up or down once its position control fails, on the time scale of the currents in the wall. The model gives
the growth rate, the stability margin, the field index and the largest shift that a control coil can reverse, with derivatives and error bars.
A closed form covers stellarators with plasma current.

`vertical_stability` ([input](../doc/user/mhd/vertical-stability.md)) is the program, `milca_vertical_stability` has the axisymmetric model
and `milca_vertical_transform` the closed form.

## Equations

A plasma of mass $M$ shifts by $\xi$ along the axis $Z$. Wall and coils carry the currents $I$ with inductances $L$ and resistances $R$:

$$M\ddot\xi = F\xi - m\cdot I,\qquad L\dot I + RI = -m\,\dot\xi + V, \tag{1}$$

$$F = 2\pi\oint k\,\partial_Z^2\psi_\mathrm{ext}\,dl,\qquad m_i = 2\pi\oint k\,\partial_{Z'}G_i\,dl,\qquad k = \frac{B_p}{\mu_0}. \tag{2}$$

$F$ is the force per shift of the outer field, $m_i$ the change of the flux through conductor $i$ per shift, $V$ the voltage of a control
coil, $\psi$ the poloidal flux over $2\pi$, $G_i$ the flux of a unit ring current through conductor $i$, $l$ the length along the plasma boundary
and $B_p$ the poloidal field on it. The surface current $k$ has the field of the plasma outside and cancels the outer field inside.

With $\xi\propto e^{\gamma t}$ and $V = 0$

$$D(\gamma) = F - M\gamma^2 - m\cdot(L + R/\gamma)^{-1}m = 0. \tag{3}$$

$D$ falls with $\gamma$, so there is one root for $D(0) = F > 0$. The outputs are

$$m_s = -\frac{D(\infty)|_{M=0}}{F},\qquad n = \frac{F}{2\pi\oint k B_Z\,dl},\qquad
\Delta Z = \frac{|y_c|\,V e^{-\gamma T}}{y\cdot Ry},\quad y = (L+R/\gamma)^{-1}m, \tag{4}$$

the stability margin $m_s$, the field index $n$ and the largest shift $\Delta Z$ that a voltage $V$ on coil $c$ reverses after the delay $T$. For
$m_s < 0$ the conductors do not hold the plasma and it moves on the Alfvén time.

$\psi_\mathrm{ext}/R\;e^{i\varphi}$ is harmonic. Its value on the boundary is $-\mu_0 S k$, its slope $g$ follows from $Sg = (\frac12 + K)\psi_\mathrm{ext}/R$,
with the single and double layers $S$, $K$ of the toroidal mode 1 in FortFEM and their exact shape derivatives.

Two plasmas are computed. In the first the current density moves rigidly. In the second the flux through the boundary moves with the plasma,
so that the boundary is one more conductor without resistance. The second is ideal MHD with a rigid shift.

Dropped terms:

- deformation of the boundary,
- resistance of the plasma, $\gamma\tau_\mathrm{plasma} \gg 1$,
- currents in the halo and on open field lines, small before the plasma touches the wall,
- thickness, ports and toroidal gaps of the wall, whose resistance per square is uniform,
- the equilibrium currents of the wall.

**Equilibrium.** The boundary comes from a VMEC file, from a table of $R$, $Z$, $B_p$, or from elongation $\kappa$ and triangularity. In the last case the current
density $\propto s_1R/R_0 + (1-s_1)R_0/R$ and a ring at the centre with the part $c$ of the current reproduce $\beta_p$ and $l_i$:

$$c = \frac{\nu}{\nu+2},\quad e^{l_i} = 1.65 + 0.89\nu,\qquad s_1 = \frac34 + \frac{\Lambda + c/2}{1-c},\quad \Lambda = \beta_p + \frac{l_i}2 - 1. \tag{5}$$

$l_i$ is normalised with the mean poloidal field of the boundary. (5) changes the growth rate by 2 to 7 % against three nested equilibria.

**External transform.** A straight ellipse whose rotational transform $\iota$ comes with the share $f$ from outside, in a confocal wall at the
distance $d$ in the elliptic coordinate:

$$\left(\frac{\gamma R_0}{\iota v_A}\right)^2 = 1 - \frac{c_w}{\kappa} - f\,\frac{1+\kappa^2}{\kappa^2},\qquad
c_w = \frac{1 + \gamma\tau_w(1+e)}{1+\gamma\tau_w(1-e)},\quad e = e^{-2d}. \tag{6}$$

$v_A$ is the Alfvén speed, $\tau_w$ the wall time. With $c_w = 1$ this is (16) of Fu [1]. For a stellarator $\kappa$ belongs to the toroidally averaged edge and
$f = -S_{12}/(S_{11}\iota)$ from [current diffusion](current-diffusion.md), the share that remains without net current.

FortSym proves the source of (5), the wall factor and the energy balance behind (6) and generates their derivatives.

## Limits

1. *Slender ring.* $F = 2\pi I B_Z n$, $n = -(R/B_Z)\,\partial_RB_Z$. The plasma is unstable for $n < 0$.
2. *Shafranov.* $B_Z = -\frac{\mu_0I}{4\pi R}\left(\ln\frac{8R}a + \beta_p + \frac{l_i}2 - \frac32\right)$.
3. *Straight ellipse, uniform current, no conductor.* With $F_0 = 2\pi R\,\mu_0I^2/(\pi\kappa a^2)$,
   $\dfrac F{F_0} = \dfrac{\kappa(\kappa-1)}{(1+\kappa^2)(1+\kappa)}$ rigid, $\dfrac{\kappa(\kappa-1)}{(1+\kappa^2)^2}$ with moving flux.
4. *Ideal wall.* $R \to 0$: $\gamma^2 = -m_sF/M$ for $m_s < 0$. The marginal confocal wall has $e = (\kappa-1)/(\kappa+1)$.
5. *Resistive wall.* $M \to 0$ and one current pattern: $\gamma = 1/(m_s\tau_w)$, proportional to the wall resistance.
6. *External transform.* Stable for $f > (\kappa^2-\kappa)/(\kappa^2+1)$ at every wall resistance.

| Test `vertical_circuits_*` | Reference | Deviation |
|---|---|---|
| `field`, D of aspect ratio 2 | $F$ and $B_Z$ of a polynomial outer field | 1e-15 |
| `field`, slender ring | limit 1 | 3e-4 |
| `shafranov`, $l_i$ 0.5 and 1.2 | limit 2 | 5e-5 |
| `ellipse`, $\kappa$ = 1.3, 1.8 | limit 3 | 3e-5 |
| `wall` | limit 4, limit 5, (6) with a resistive wall | 1e-6, 3e-3, 3e-3 |
| `shift`, one coil pair | $\gamma$ and $F\,\Delta Z = m V e^{-\gamma T}/R$ with ring formulas | 6e-3, 2e-3 |
| `invariance` | common shift, current, length | 1e-13 |
| `derivative`, 13 inputs, 4 outputs | fourth-order differences | 3e-7 |
| `closed` | limit 6, derivatives of (6) | exact, 1e-8 |

## Comparison with other calculations

**Ideal MHD of MILCA**, mode family n = 0, $\kappa$ = 1.6, confocal wall (`vertical_stability_circuits`), second plasma of the model:

| $R_0/a$ | Wall | $\gamma R_0/v_A$, MHD | circuits | Difference |
|---|---|---|---|---|
| 20 | none | 0.3040 | 0.3037 | -0.1 % |
| 20 | ideal, at 3.5 a | 0.1990 | 0.1988 | -0.1 % |
| 20 | resistive, at 2.4 a | 0.1280 | 0.1280 | -0.05 % |
| 4 | none | 0.2753 | 0.2677 | -2.8 % |
| 4 | resistive, at 2.4 a | 0.1117 | 0.1105 | -1.1 % |

The model leaves out the deformation of the plasma, which ideal MHD contains.

**Stellarators with current in ideal MHD**, helical boundary with five periods, averaged $\kappa$ = 1.6, $R_0/a$ = 20, $\gamma$ in 1/s
(`vertical_stability_program`):

| $f$ | 0 | 0.059 | 0.132 | 0.205 | 0.245 | 0.262 | 0.278 | 0.293 | 0.305 |
|---|---|---|---|---|---|---|---|---|---|
| $\iota$ | 0.3 | 0.3 | 0.3 | 0.3 | 0.25 | 0.3 | 0.22 | 0.3 | 0.2 |
| MHD | 14080 | 12670 | 10620 | 7980 | 4760 | 4930 | 1970 | 1610 | stable |
| (6) | 14060 | 12580 | 10230 | 7050 | 3630 | 2390 | stable | stable | stable |

External transform removes the instability in both. Ideal MHD needs $f$ between 0.293 and 0.305, (6) gives 0.270. At $f$ = 0.203
(6) gives 13 % less than ideal MHD for $R_0/a$ = 40 and 80, so the difference is not toroidal. (6) leaves out the helical part of the shape, 0.15 a here.

**FreeGSNKE 4.0.0** (LGPL-3.0), synthetic tokamak with 48 passive bars and six coil pairs, same conductors
([script](../benchmarks/vertical-stability/README.md)). Its growth rate includes the deformation:

| $\kappa$ | $F$ [N/m], FreeGSNKE / MILCA | $m_s$ rigid | $\gamma$ [1/s], FreeGSNKE / MILCA |
|---|---|---|---|
| 1.38 | 1.2196e5 / 1.220e5 | 0.5642 / 0.5644 | 955 / 1012 |
| 1.57 | 1.5358e5 / 1.536e5 | 0.1866 / 0.1866 | 3633 / 3162 |
| 1.59, peaked current | 1.3382e5 / 1.339e5 | 0.3109 / 0.3106 | 1653 / 1733 |

## Comparison with experiments

**TCV**, 19 discharges of Hofmann et al. [2], $\kappa$ 1.43 to 1.75, triangularity -0.26 to 0.35, height 0 to 0.29 m, 250 kA, measured to 6 %. The vessel is a
uniform rectangle with the published 49 µΩ. $\beta_p$ = 0.3, $l_i$ = 1 and $a$ = 0.235 m are assumed, since [2] does not list them. No value is adjusted.

| Plasma | $\gamma$, MILCA over measurement |
|---|---|
| rigid current | median 0.64, 0.43 to 0.87 |
| moving flux | median 0.53, 0.21 to 0.74 |
| rigid current, $l_i$ = 0.8 / 1.2 | median 0.50 / 0.78 |
| rigid current, $a$ = 0.225 m | median 0.84 |

- The rise with $\kappa$ and the fall with the height above 0.16 m are reproduced in sign. The measured rate falls from 361 to 165 1/s with rising triangularity, the
  computed one only from 171 to 104 1/s, so the model fails at negative triangularity.
- The authors find agreement with a deformable plasma (NOVA-W) and 40 % less for their rigid one at triangularity -0.27.
- Grade D of the [knowledge tables](../knowledge/FORMAT.md). The program prints the rate multiplied by the measured ratio, 1.57 (1.15 to 2.34).

**Margins.** Control was lost below $m_s$ of 0.10 in TCV, 0.16 in DIII-D and 0.26 in Alcator C-Mod [3]. A calculated $\Delta Z/a$ of 4 % is
marginal there and 2 % leads to loss. Shapes are not listed, so (4) is not tested by these values.

**Stellarator.** The Compact Toroidal Hybrid with current drifts vertically at low $f$ and high $\kappa$ for $f$ = 0.04 to 0.50 and $\kappa$ = 1.4 to 2.2 [4]. The abstract calls this
consistent with analytic theory. Limit 6 is $f$ = 0.19 to 0.45 in that range. The full text was not accessible, so no number is compared.

## Range of validity

- Axisymmetric plasma with closed surfaces, before it touches the wall. A plasma with X-points needs a boundary slightly inside the separatrix.
- Stellarators without net current have $f = 1$ and no such instability. The field index is no criterion there [1].
- (6) treats the helical shape through averages. It neglects coils and gives the wall only as a confocal ellipse.

## Open points

- Deformation of the plasma, the likely cause of the missing dependence on triangularity.
- Measured growth rates of a second device with published shapes and vessel.
- Coils in stellarators.

## References

1. G. Y. Fu, PPPL-3368 (1999), [doi:10.2172/14334](https://doi.org/10.2172/14334).
2. F. Hofmann et al., Nucl. Fusion 37, 681 (1997), [doi:10.1088/0029-5515/37/5/i10](https://doi.org/10.1088/0029-5515/37/5/i10), read as report LRP 562/96.
3. D. A. Humphreys et al., IAEA Fusion Energy Conference 2008, IT/2-4Rb.
4. M. C. ArchMiller et al., Phys. Plasmas 21, 056113 (2014), [doi:10.1063/1.4878615](https://doi.org/10.1063/1.4878615), abstract.
