# Field and superconductor of the coils

The largest field at a conductor and the critical surface of its superconductor limit the field on the axis, and with it the fusion power and the size of a
reactor. The model gives both for the coils of a tokamak or stellarator in fast algebra with exact derivatives.

`device_engineering` ([input](../doc/user/device-engineering.md)) is the program, `milca_conductor_field` and `milca_superconductor` are the modules.
Pointwise mathematics is generated from `gen/gen_magnets.f90`, which also proves that the field of the bar has no divergence.

## Largest field at the conductor

The winding pack is a rectangle of depth $d$ along the radius and width $w$ along the torus with a uniform current density and the current $I$.

**Straight legs of a tokamak.** $n$ bars of infinite length at the radius $r_i$ and $n$ return legs at $r_o$. At the distance $(u, v)$ from the axis of one bar with the
half sides $a = d/2$, $b = w/2$,

$$B_u = -\frac{\mu_0I}{4\pi}\frac{1}{2ab}\sum_{s,t=\pm1}st\left[\tfrac12P\ln(P^2+Q^2)+Q\arctan\frac PQ\right],\qquad P = u-sa,\quad Q = v-tb, \tag{1}$$

and $B_v$ with $P$, $Q$ exchanged and the other sign. The largest value is searched on the surface of the pack. The current follows from the field on the axis,
$I = 2\pi R_0B_0/\mu_0n$.

**Coils of any shape** are closed lines from a MAKEGRID file. At a point with the curvature $\kappa$ and the directions $\mathbf p$, $\mathbf q$ of the section [1],

$$\mathbf B = \mathbf B_\text{bar} + \mathbf B_\kappa + \mathbf B_\text{line} + \sum_{k\ne\text{own}}\mathbf B_k, \tag{2}$$

with (1), its correction of first order in $\kappa$, the integral over the own line with the regularised distance $|\mathbf r|^2+\delta ab$, and the other coils as lines. $\mathbf p$ points
away from the centre of the coil. Force per length: $I\,\mathbf t\times(\mathbf B_\text{line}+\sum\mathbf B_k)$.

| Neglected | Error |
|---|---|
| legs: bends at their ends | up to 1.5 % more, see below |
| coils of any shape: second order in $d/R_\kappa$ | 0.4 % at $d/R_\kappa = 0.15$, 1.3 % at 0.3 |
| turns, insulation and grading inside of the pack | not estimated |
| plasma, central solenoid and poloidal field coils | not included. Give their field as part of the own geometry |

For legs the program states 1.5 %. For coils of any shape it adds up $0.19\,(d/R_\kappa)^2$ with the largest curvature within $d$ of the place, $|d^2-w^2|/12r^2$ of the field of every other coil at the distance $r$,
because a line replaces its section, and the change with twice as many points of the lines. The errors of the input come on top. $d$ is the larger side, $w$ the other one.
It warns if $d/R_\kappa$ exceeds 0.3.

## Critical surfaces

$j_c$ is the current density of the superconductor without copper, for a tape that of its whole section. $t = T/T_{c0}$.

| Conductor | Formula | Coefficients | Range |
|---|---|---|---|
| NbTi [2] | $j_c = \dfrac{C}{B}\,b^\alpha(1-b)^\beta(1-t^{1.7})^\gamma$, $b = B/B_{c20}(1-t^{1.7})$ | LHC strand: $B_{c20}$ 14.5 T, $T_{c0}$ 9.2 K, $\alpha$ 0.57, $\beta$ 0.9, $\gamma$ 2.32, $C$ 27.04 T, times 3000 A/mm² | 1 to 11 T, 1.9 to 6 K |
| Nb₃Sn [3] | $j_c = \dfrac{C}{B}\,s(\epsilon)(1-t^{1.52})(1-t^2)\,b^p(1-b)^q$, $B_{c20}$ and $T_{c0}^3$ proportional to $s$ | strand of the ITER solenoid insert [4]: 29.39 T, 16.48 K, $p$ 0.556, $q$ 1.698, $C_{a1}$ 45.74, $C_{a2}$ 4.431, $\epsilon_{0a}$ 0.232 % | 5 to 15 T, 4.2 to 12 K, -0.9 to 0.3 % |
| REBCO [5] | $j_c = j_0\,(B/19\,\mathrm T)^{-\alpha}\,e^{-(T-4.2\,\mathrm K)/T^*}$, field across the tape | $j_0$ of the own tape, $\alpha$ 0.65, $T^*$ 25 K | 0.5 to 19 T, 4.2 to 40 K |

- Error 10 % within the range. For Nb₃Sn 30 % unless `measured_density` gives the strand at 12 T and 4.2 K, because strands of different makers differ by that much (below).
- Outside of the range the program warns and adds 100 % per width of the range. This slope is a convention, not a measurement.
- REBCO: a tape at a small angle to the field carries more, strain is not modelled.

The current-sharing temperature solves $j_c(B,T_{cs},\epsilon) = I/A$ by Newton's method with its derivatives from the implicit equation. The strain margin of Nb₃Sn is the interval of
strain around the operating point in which $j_c > I/A$.

## Checks

| Check | Result | Bound |
|---|---|---|
| 400 legs that fill the ring against Ampère's law | 2.5443 and 2.5397 T | gaps between rectangles |
| thin legs against lines | 2e-4 | |
| 16 thick legs against up to 1600 lines per leg, extrapolated | 9.28747 and 9.28728 T | first order of the sum |
| circle of 1 m with sides 0.1 and 0.15 m against the integral over its volume | -0.42 %, twice the section -1.31 % | second order in $d/R$ |
| two bent coils against lines over the section | -0.6 % | the same |
| five non-planar coils of W7-X, 96 lines in each section, extrapolated | 6.75 and 6.80 T, -0.8 % | second order at $d/R_\kappa = 0.37$, 2.6 % |
| the same coils, stated error | 1.3 % for 160 points. 1.4 % for 16 points, whose field is 1.6 % low | the deviation |
| racetrack coils: (2) half way up the leg against (1) | 0.06 % | 0.3 % |
| cable of the ITER solenoid insert, six current-sharing temperatures of 7.2 to 8.3 K [4] | up to 0.13 K | 0.2 K. The strain law was fitted to this cable |
| NbTi at 1.9 K, 10 and 9 T against the specified minimum of LHC strands [8] | +12 and +8 % | above it, by less than twice the error |
| critical temperature of NbTi at 5 T [7] | 7.174 and 7.17 K | 0.03 K |

The field is largest where the bend of a D- or racetrack-shaped coil begins: 1.4 % above the middle of the leg for racetracks, -0.2 to 1.2 % for five D-shaped coil sets.

## Published designs

Table [`magnets.csv`](../benchmarks/engineering/magnets.csv), script `magnets.py`.

| Quantity | MILCA | Published | Deviation | Cause |
|---|---|---|---|---|
| W7-X at the nominal 17.6 kA per turn [9], pack of 12 times 9 conductors of 16 mm | 6.75 T | 6.7 T [6] | 0.7 % | [6] does not say at which current |
| the same at 3 T on the axis, 15.3 kA | 5.86 T | 6.7 T [6] | -13 % | **undecided**: [6] lists 3 T and 6.7 T without the currents |
| W7-X, temperature margin with its specified critical current | 0.92 K | about 1 K [9] | -8 % | rounding of the published value |
| ITER TF, pack 0.80 and 0.70 m wide | 11.3, 11.7 T | 11.8 T [7] | -4, -1 % | pack is no rectangle, field of the other coils is not included |
| ITER TF, $I/I_c$ at 5.0 K from $T_{cs}$ = 6.03 K, 11.8 T, -0.5 % | 0.747 | 0.765 [7] | -2.4 % | within the error |
| ITER CS Incoloy, 4.7 K, 5.8 K, 13.5 T, -0.15 % | 0.782 | 0.774 [7] | 1.1 % | within the error |
| ITER CS steel, the same at -0.5 % | 0.683 | 0.735 [7] | -7.0 % | within the error |
| NbTi strand of ITER, 5 T, 4.2 K | 2931 A/mm² | 2900 A/mm² [7] | 1.1 % | within the error |
| Nb₃Sn strand of ITER in 2001, 12 T, 4.2 K, -0.25 % | 1044 A/mm² | 650 A/mm² [7] | 61 % | required value for a strand of 2001 against a measured later one. Use `measured_density` |

The size of the W7-X pack is inferred from its conductor and the number of turns, and the planar coils carry no current. By Ampère's law the nominal current gives a mean of 3.46 T at
5.5 m, more than the 3 T of the table. The largest field holds for the nominal current or for a case with planar coils, which the source does not say. The ITER pack is read from the
drawing of [7] (see [coil stress](coil-stress.md)). It is narrower at its inner face than the 0.80 m in front, so 0.70 m, the mean width that holds its 134 turns, is given too.

## Comparison with PROCESS

[PROCESS](https://github.com/ukaea/PROCESS) (MIT), its functions called with the same fields, temperatures, strains and sections.

| Quantity | MILCA over PROCESS | Cause |
|---|---|---|
| largest over axisymmetric field, 16, 18, 20 coils, 55 sections | -0.3 to -4.9 % | its four-coefficient fit cannot follow (1) closer than ±1.8 %, and D-shaped coils have up to 1.2 % more at the bend. About 2 % remain **open**: the calculations behind the fit are not public |
| Nb₃Sn, strand of ITER | 0 to +29 % | other strand, 19922 against 21851 A T and other exponents |
| Nb₃Sn, strand of Western Superconducting | +12 to +28 % | other strand |
| NbTi, law of Lubell | -13 to +26 % | its law is linear in $B$. It misses the measured rise at low field |
| REBCO, shape in $B$ and $T$ from 19 T, 4.2 K | 0 to -5 % at 4.2 K, -16 to -31 % at 20 and 30 K | other tapes: 1.5 times less loss of current between 4.2 and 30 K. **Open** which tape a design uses, so measure it |

The differences between strands are larger than the error of each fit. A design needs the measured density of its own strand or tape.

## Limits

- A hot spot in a quench, alternating current losses and stability of the cable are not included.
- No uncertainty is given for the field inside of a graded winding pack.
- The whole set of 50 to 70 stellarator coils takes 1.5 s on six threads, legs take 1 ms.

## Sources

1. M. Landreman, S. Hurwitz, T. M. Antonsen, *Efficient calculation of self magnetic field, self-force, and self-inductance for electromagnetic coils. II*, arXiv:2310.12087.
2. L. Bottura, *A practical fit for the critical surface of NbTi*, IEEE Trans. Appl. Supercond. 10 (2000) 1054.
3. L. Bottura, B. Bordini, *Jc(B,T,ε) parameterization for the ITER Nb3Sn production*, IEEE Trans. Appl. Supercond. 19 (2009) 1521.
4. N. Martovetsky et al., test of the ITER central solenoid insert, OSTI 1427600.
5. C. Senatore et al., *Field and temperature scaling of the critical current density in commercial REBCO coated conductors*, Supercond. Sci. Technol. 29 (2016) 014002.
6. M. Wanner, *Design goals and status of the Wendelstein 7-X project*, 12th International Stellarator Workshop, Madison (1999), table 1.
7. ITER Plant Description Document, chapter 2.1, G A0 FDR 1 01-07-13 (2001), tables 2.1.3-1 to 2.1.3-4.
8. L. Evans, P. Bryant (eds.), *LHC Machine*, JINST 3 (2008) S08001, table 3.1.
9. T. Rummel et al., *The superconducting magnet system of the stellarator Wendelstein 7-X*, pure.mpg.de item 2145960.
