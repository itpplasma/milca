# Start of a plasma with cyclotron waves

Can a beam of cyclotron waves ionise the gas, and how much of it does the first thin and cold plasma absorb? The program `ec_startup`
([use](../doc/user/mhd/electron-cyclotron-start-up.md)) answers both for a beam across the field.

## One electron in the beam

Before the breakdown an electron crosses the beam without collisions. With the action $I=p_\perp^2/2$ in $mc$, the strength $\epsilon=eE/(m\omega c)$, the mismatch
$\delta=1-\omega/(n\Omega)$ and the phase $\theta$ against the wave, the average over the gyration gives for the X mode across the field

$$H = \delta I-\tfrac12I^2+\epsilon\,\Theta_n(I)\cos n\theta,\qquad \Theta_1=\tfrac12\sqrt{2I},\quad \Theta_2=I,\quad \Theta_3=\tfrac98I\sqrt{2I}. \tag{S1}$$

If the crossing is slow against the period of this motion, an electron at rest keeps nothing or the action of the orbit through the saddle at the strength
where it opens. That is $2\delta$ for both harmonics:

$$W = 2\delta\,mc^2\quad\text{for}\quad 0<\delta<\delta_n,\qquad \delta_1=\Big(\frac{27\epsilon^2}{32}\Big)^{1/3},\quad \delta_2=\epsilon. \tag{S2}$$

For $n\ge3$, $\Theta_n$ vanishes faster than $I$, and an electron at rest stays there. So $W\propto P^{1/3}$ and $P^{1/2}$ for the first and second harmonic. The theory is that of [1, 2],
derived here again.

## Thin plasma

The optical depth across a field $\propto1/R$ is the integral of the relativistic absorption of [the rays](electron-cyclotron-waves.md). With the absorbed fraction $a$ of one pass and the
loss $w$ of a pass elsewhere, equal passes give in total

$$A = \frac{a}{a+(1-a)w}. \tag{S3}$$

## Checks

| Test `ec_startup_*` | Independent solution | Difference |
|---|---|---|
| `orbit` | (S2) against the relativistic orbit in the fields without any average, 12 electrons, $n=1$ and 2 at $0.6\,\delta_n$ and $0.9\,\delta_n$ | 1 to 3 % |
| `window` | no energy at $1.1\,\delta_n$ and $-0.6\,\delta_n$ | below 3 % of $2\lvert\delta\rvert$ |
| `third` | third harmonic, energy over that of the second | 3e-4 |
| `published` | orbits of [2], 170 GHz, 1 MW, 0.1 m: 52, 78, 103 eV | 51, 77, 102 eV, reading error 4 eV |
| `published` | end of the window, $1.20\times10^{-4}$ | $1.203\times10^{-4}$ |
| `depth` | limits of low temperature, O1, X2, O2 | 4e-7, 3e-4 (density), 2e-5 |
| `depth` | X2 behind its cut-off $X=1-Y$, also above the upper hybrid density | 0 |

Between 8 and 12 of the 12 electrons are caught, depending on $\delta$ and $n$. The probability of one half that [2] uses is no general value.

## Results

140 GHz, 1 MW, radius 0.03 m, resonance at 5.5 m, 5 % loss per pass (`examples/heating/start_up.nml`):

| Harmonic | Largest gain | Over 13.6 eV | Width of the resonance |
|---|---|---|---|
| 1 | 6.0 keV | 440 | 32 mm |
| 2 | 0.50 keV | 37 | 2.7 mm |
| 3 | 0 | 0 | |

| State | X2, one pass | X2, all | O2, one pass | O2, all |
|---|---|---|---|---|
| $10^{17}$ m⁻³, 10 eV | 8e-4 | 0.016 | 2e-8 | 3e-7 |
| $10^{18}$ m⁻³, 20 eV | 0.016 | 0.25 | 6e-7 | 1e-5 |
| $10^{19}$ m⁻³, 50 eV | 0.34 | 0.91 | 4e-5 | 7e-4 |
| $10^{19}$ m⁻³, 500 eV | 0.98 | 1.00 | 4e-3 | 0.07 |

The second harmonic has to start in the X mode. The O mode is absorbed only after the plasma is dense and hot.

## Limits

- The start of the avalanche, its duration and the burn-through of impurities are not calculated. The model of a stellarator start by
  [Johansson et al.](https://doi.org/10.1088/1741-4326/ae2b84) was not available in full text.
- WEGA (28 GHz, X2, hydrogen and helium) measured a delay of 4 ms at 7 kW and 18 to 60 ms at 2.8 kW [3]. (S2) gives no delay, and the source states no radius of the beam, so this is not compared.
- (S2) needs $p_\parallel^2$ far above the ponderomotive barrier and a slow crossing. Electrons that already have energy, waves along the field and the O mode are not covered.
- (S3) takes the same absorption and mode in each pass. `ec_heating` with `passes` follows them.
- The optical depth is that of a Maxwellian, which electrons accelerated by (S2) are not.

## References

1. D. Farina, Nuclear Fusion 58 (2018) 066012, [doi](https://doi.org/10.1088/1741-4326/aabaa7). Abstract, theory read in [2]
2. J. Gwak et al., Nuclear Fusion 65 (2025) 056038, [doi](https://doi.org/10.1088/1741-4326/adc9c4), CC BY 4.0, figure 3
3. M. Preynas et al., 20th Topical Conference on Radio Frequency Power in Plasmas (2013), [MPG.PuRe 2033657](https://pure.mpg.de/pubman/item/item_2033657)
