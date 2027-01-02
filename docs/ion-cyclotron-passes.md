# Fast wave over several passes

How much of a fast wave does one pass through the layer of a resonance absorb, and what do many passes add up to? `ic_pass` (`src/mhd/ic_passes.f90`) answers this on a line across the
plasma with one equation of second order in milliseconds, where the [full wave](ion-cyclotron-waves.md) takes seconds on a line and minutes in a plane.

## Equation

$N_\parallel$ and the profiles are given along $R$. The components $E_1$ along $R$ and $E_\parallel$ follow from the first and third row of the wave equation with the
[response at any Larmor radius](ion-cyclotron-waves.md#response-of-the-plasma). The second row is then

$$N^2E=K(N^2)E,\qquad K=\varepsilon_{22}-N_\parallel^2+\varepsilon_{21}\frac{E_1}E+\varepsilon_{23}\frac{E_\parallel}E. \tag{1}$$

$K$ is linearised around the Alfvén wave $N_A^2=\sum_sX_s/Y_s^2$, $K=K_0+K_1N^2$. With $N^2\to-k_0^{-2}d^2/dR^2$ and the order that conserves power

$$\frac d{dR}\Big[(1-K_1)\frac{dE}{dR}\Big]+k_0^2K_0E=0. \tag{2}$$

**Power.** $\mathrm{Im}\,K_0|E|^2$ and $\mathrm{Im}\,K_1|dE/dR|^2$ divide over the species like $\mathrm{Im}\,\mathbf E^*\cdot\chi_s\mathbf E$. Transmission, reflection and the parts add up to 1.

**Conversion.** Where the coefficient of $E_1$ vanishes, the wave feeds a short one. A loss as wide as four cells takes this power, which does not depend on the width, as `converted`. Where
$|K_1|>\tfrac12$ a second wave propagates along with the fast one. There $K_1$ is limited, and the whole absorption counts as converted.

**Passes.** With reflections $r_i$, transmissions $t_i$ and absorbed parts $a_i$ for waves from large (1) and small $R$ (2), and walls that absorb the fraction $w$, the power $F_i$ that enters
the plasma from each side is

$$F_1=1+(1-w)(r_1F_1+t_2F_2),\qquad F_2=(1-w)(r_2F_2+t_1F_1),\qquad a=a_1F_1+a_2F_2, \tag{3}$$

without interference between the passes.

## Checks

`ic_waves_passes`, one line with a linear field, 5e19 m⁻³, 3 keV. H in D at its gyrofrequency (1 to 6 %) and at its second harmonic (10 %). Parts of the power of one pass, full wave / (2):

| H, side of the antenna | Transmitted | H | D | Converted in (2) |
|---|---|---|---|---|
| 1 %, large $R$ | 0.239 / 0.229 | 0.444 / 0.279 | 0.263 / 0.187 | 0.198 |
| 3 %, large $R$ | 0.058 / 0.041 | 0.726 / 0.726 | 0.113 / 0.069 | 0.000 |
| 6 %, large $R$ | 0.010 / 0.001 | 0.608 / 0.619 | 0.037 / 0.024 | -0.003 |
| 10 %, second harmonic, large $R$ | 0.502 / 0.481 | 0.541 / 0.501 | 0.001 / 0.001 | 0.000 |
| 1 %, small $R$ | 0.246 / 0.229 | 0.242 / 0.290 | 0.038 / 0.089 | 0.372 |
| 3 %, small $R$ | 0.051 / 0.041 | 0.090 / 0.068 | 0.001 / 0.005 | 0.850 |
| 6 %, small $R$ | 0.006 / 0.001 | 0.004 / 0.000 | 0.000 / 0.000 | 0.979 |
| 10 %, second harmonic, small $R$ | 0.502 / 0.481 | 0.428 / 0.518 | 0.037 / 0.001 | 0.000 |

- Transmission within 0.021.
- From large $R$ the converted wave runs into the layer. H, D and the converted part together agree within 0.05, which shows at 1 % H that the converted wave gives its power mostly to H.
- From small $R$ the converted wave leaves the line of the full wave without being absorbed.
- At the second harmonic (2) has no conversion and gives this tenth to H.

The bounds of the test, 0.025 for the transmission and 0.05 for the powers, or 0.1 for H at the second harmonic, are the errors of (2). Both calculations share the response of the plasma.
The sum (3) agrees with the wave followed from wall to wall to 1e-10.

## Open points

- The line has to be given. Lines of a tokamak or stellarator, the spread of the wave over surfaces and the correction of (2) by the full wave are missing.
- The species that absorbs the converted wave is not determined.
- (3) needs a wall loss and ignores the phase, which matters where one pass absorbs little.
