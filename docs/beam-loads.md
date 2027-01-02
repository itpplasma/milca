# Loads of beams and lost fast ions on the wall

Where does the power of a neutral beam meet the wall that the plasma does not absorb, how large is the load with its error, and after which time is the surface too hot?

`neutral_beam` follows the lines of the beam to the triangles of a wall, `alpha_orbits` [the lost ions](fast-ions.md#to-the-wall). `wall_heat` adds both on the same triangles
([input](../examples/beam-loads/heat.nml), [keys](../doc/user/mhd/beam-loads.md)). The wall is that of [`edge_divertor`](edge-divertor.md): a polygon that turns around the axis, or a file of triangles.

## Equations

A beamlet leaves the grid at the place \((h,v)\), horizontal and vertical, along \(\mathbf a+\alpha_h\mathbf e_h+\alpha_v\mathbf e_v\), \(\mathbf a\) the axis of the beam. With the focal lengths \(F\) and the divergences \(\delta\) in both directions

\[ p(\alpha_h,\alpha_v)=\frac1{\pi\delta_h\delta_v}\exp\Big[-\frac{(\alpha_h+h/F_h)^2}{\delta_h^2}-\frac{(\alpha_v+v/F_v)^2}{\delta_v^2}\Big],\qquad h,v\ \text{uniform on the grid}. \tag{1} \]

Each of \(n\) independent lines \(j\) drawn from (1) carries the power

\[ P_j=\frac{P_b}n\sum_k c_k\exp\Big(-\int n_e\sigma(E/k)\,dl\Big), \tag{2} \]

\(P_b\) the power of the beam, \(c_k\) its shares at \(E,E/2,E/3\), and the integral through the plasma with the [stopping cross section](neutral-beams.md#attenuation) \(\sigma\). Its derivatives in density, temperature, \(Z_{\rm eff}\), energy and
\(\sigma\) are (5) there. A line through nothing but vacuum keeps its power. Load and standard error on a triangle \(t\) of the area \(A_t\), for lines and for lost ions of energy \(E_j\) and \(w_j\) ions per second with \(P_j=w_jE_j\):

\[ q_t=\frac1{A_t}\sum_{j\in t}P_j, \tag{3} \]
\[ \delta q_t=\frac1{A_t}\Big(\sum_{j\in t}P_j^2\Big)^{1/2}. \tag{4} \]

The largest \(q_t\) is too large on average, because noise takes part in the choice of \(t\). With the markers in two halves and \(t_1,t_2\) the triangles that they choose,

\[ q_{\rm least}=\tfrac12\big(q^{(2)}_{t_1}+q^{(1)}_{t_2}\big),\qquad \langle q_{\rm least}\rangle\le q_{\max}\le\langle\max_tq_t\rangle. \tag{5} \]

`peak_MW_m2` is the right side and `least_MW_m2` the left one. Their distance shows whether the markers suffice for the triangles.

A plate of thickness \(d\), conductivity \(\lambda\) and heat capacity \(C\) per volume, cooled at its back with the coefficient \(H\), gets warmer at its face under a constant load from \(t=0\) by

\[ \Delta T=\frac{qd}\lambda\Big[1+\frac1B-\sum_i\frac{2(\mu_i^2+B^2)}{\mu_i^2(\mu_i^2+B^2+B)}e^{-\mu_i^2f}\Big],\qquad \mu_i\tan\mu_i=B=\frac{Hd}\lambda,\quad f=\frac{\lambda t}{Cd^2}, \tag{6} \]
\[ \Delta T=\frac{qd}\lambda\Big[f+\frac13-\sum_{i\ge1}\frac{2}{(\pi i)^2}e^{-(\pi i)^2f}\Big]\quad(H=0), \tag{7} \]
\[ \Delta T=2q\Big(\frac t{\pi\lambda C}\Big)^{1/2}\quad(f<0.04,\ \text{error below }10^{-9}). \tag{8} \]

`time_s` is the time until \(\Delta T\) reaches `limit_temperature` \(-\) `start_temperature`, its error \(\delta t=\delta q\,\partial_q\Delta T/\partial_t\Delta T\).

## Checks

Tests `beam_loads` and `beam_loads_program`. No reference uses the routine that it checks.

| Check | Reference | Result | Bound |
|---|---|---|---|
| load on a plane that is tilted in two directions, two focal lengths and divergences, 400000 lines | sum over the grid of the density (1) at each triangle | mean square of the deviation over its variance \(1-0.01\) | \(1\pm0.40\), 4 σ |
| load on a cylinder, parallel lines | density times cosine of the incidence | \(1-0.04\) | \(1\pm0.13\), 4 σ |
| (4) | binomial distribution | 1.000 | 2 % |
| sum over the triangles | power of the beam | 10⁻¹⁵ | 10⁻¹² |
| (5), uniform load of 20 lines per triangle on 200 triangles, 400 runs | exact load; largest of 200 Poisson numbers | 0.985 ± 0.011 ; 1.00 | 4 σ |
| (6), (7), (8) from \(f=0.02\) to 2 | Crank-Nicolson steps of the heat equation | 8·10⁻⁵ | 10⁻³ |
| wall power in a tokamak | shine-through of the account | rounding | 10⁻⁶ |
| no plasma | whole power on the wall | rounding | 10⁻⁶ |
| derivative in the density, every line | run at 1 % more density, which the exponent follows but for the cross section | 2·10⁻⁴ of the change | 2·10⁻³ |

## Comparison with BBNBI

The [beam of the example](../examples/beam-loads/beam.nml), 80 keV deuterium from a grid of 22 × 50 cm, in BBNBI of ASCOT5 [2] and here, a million lines each, \(Z_{\rm eff}=1\), the same field, wall and stopping cross section
([input and table](../benchmarks/beam-loads/README.md)).

| | no plasma, MILCA | BBNBI | plasma, MILCA | BBNBI |
|---|---|---|---|---|
| power on the wall over that of the beam | 1 | 1.0000 ± 0.0004 | 0.04895 ± 0.00006 | 0.04934 ± 0.00025 |
| mean toroidal angle | 115.21° ± 0.03° | 115.16° ± 0.04° | 75.26° ± 0.03° | 75.60° ± 0.14° |
| root mean square width | 34.47° ± 0.02° | 34.49° ± 0.03° | 27.57° ± 0.03° | 27.82° ± 0.10° |
| root mean square height | 11.377 ± 0.008 cm | 11.378 ± 0.009 cm | 10.46 ± 0.01 cm | 10.48 ± 0.04 cm |
| largest power on a cell of 4 cm | 27.6 ± 0.2 kW | 27.7 ± 0.3 kW | 0.63 ± 0.01 kW | 0.63 ± 0.04 kW |
| square of the difference over its variance, mean over the cells | 1.03 ± 0.06, 668 cells | | 0.97 ± 0.09, 254 cells | |

All differences are within 2.4 standard errors. The comparison does not test the cross section, which is common. The axis of this beam passes the centre of the torus at 1.15 m, between the column and the plasma, so that most lines cross the plasma twice.
With the first passage alone 0.093 of the power reaches the wall.

## Lines and triangles

Lower and upper estimate (5) of the largest load [MW/m²] with the standard error (4) of the upper one, 2 MW ([script and table](../benchmarks/beam-loads/README.md)):

| Cells | Lines | no plasma | plasma |
|---|---|---|---|
| 8 cm | 2000 | 13.2 to 18.2 ± 3 | 0.241 to 1.15 ± 0.3 |
| 8 cm | 8000 | 15.4 to 16.1 ± 1 | 0.674 to 0.846 ± 0.1 |
| 8 cm | 32000 | 14.2 to 15.8 ± 0.6 | 0.633 to 0.774 ± 0.06 |
| 8 cm | 128000 | 16.4 to 16.4 ± 0.3 | 0.748 to 0.748 ± 0.03 |
| 4 cm | 2000 | 18.5 to 25.1 ± 6 | 0 to 1.81 ± 0.7 |
| 4 cm | 8000 | 15.6 to 21.2 ± 3 | 0.695 to 1.18 ± 0.3 |
| 4 cm | 32000 | 15.2 to 17.5 ± 1 | 0.614 to 0.916 ± 0.1 |
| 4 cm | 128000 | 16.7 to 17.7 ± 0.6 | 0.644 to 0.826 ± 0.06 |
| 2 cm | 2000 | 10.6 to 47.6 ± 20 | 0 to 4.11 ± 2 |
| 2 cm | 8000 | 6.61 to 31.7 ± 6 | 0.948 to 2.73 ± 0.9 |
| 2 cm | 32000 | 13.6 to 21.8 ± 3 | 0.932 to 1.44 ± 0.3 |
| 2 cm | 128000 | 15.1 to 18.6 ± 1 | 0.738 to 1.09 ± 0.1 |

Without plasma the load is the same on cells of 8, 4 and 2 cm within its error of 2 to 7 %. The largest load of too few lines is several times too high. With 200 lines on the cell of the peak the estimates differ by 15 %, with 900 by 6 %. Equal numbers mean that both halves choose the same
triangle. The default triangles of a wall polygon are as long as its sides and hide the peak: with the 4 cm in toroidal direction alone the example has half of it.

## Limits and cost

- Published loads of beam dumps give no shape of the tiles and no angle of incidence. Source 7 of W7-X on a plane perpendicular to its axis, without plasma, has by (1) 20 MW/m² for 2 MW and 1° at a distance of 10 m and 29 MW/m² at 8.4 m. The calculation of [3] has 20 MW/m²
  on the real dump. This is no test. The shine-through itself is compared with measurements [there](neutral-beams.md#comparison-with-experiments).
- The derivatives hold for a fixed wall. A triangle on which no line falls has none.
- The temperature is that of a plate with constant properties under a constant load, without radiation.
- A line costs 30 ms on one core in the tokamak of the example, most of it for its passages through the plasma. 20000 lines take 10 minutes on one core.

## Sources

1. H. S. Carslaw and J. C. Jaeger, Conduction of Heat in Solids, 2nd ed., Oxford (1959), 3.11.
2. O. Asunta et al., Comput. Phys. Commun. 188, 33 (2015), [doi](https://doi.org/10.1016/j.cpc.2014.10.024). Code: [ASCOT5](https://github.com/itpplasma/ascot5), commit 5d7ecde1, LGPL-3.0, no code taken.
3. S. Äkäslompolo et al., [arXiv:1906.02434](https://arxiv.org/abs/1906.02434).
