# Power, pulse, mass and cost of a plant

What reaches the grid is a difference of large numbers: half of the electric power of present designs drives their own heating, pumps and refrigerators. The model adds them up with exact derivatives,
gives the length of an inductive tokamak pulse, the mass around the plasma and the published band of costs.

`device_engineering` ([input](../doc/user/device-engineering.md)) is the program with the namelists `&pulse`, `&core_mass` and `&plant`, `milca_power_plant` and `milca_pulse_length` are the modules. Pointwise
mathematics is generated from `gen/gen_plant.f90`. Fusion, neutron and heating power have the names and definitions of the [power account](power-ledger.md).

## Electric power

With the neutron power $P_n$, the charged products $P_c$, the heating $P_h$ and the multiplication $M$ of the blanket

$$
P_{th} = (1+f_p)\,(MP_n + P_c + P_h),\qquad P_{net} = \eta P_{th} - \sum_i\frac{P_{h,i}}{\eta_i} - \frac{f_p(MP_n+P_c+P_h)}{\eta_p} - P_{cold}\frac{T_0-T_c}{T_c\,\eta_C} - P_{base}. \tag{1}
$$

- $f_p$ is the pump power in the coolant over its heat. All of it returns to the turbine.
- The refrigerator takes the heat $P_{cold}$ at $T_c$ and releases it at $T_0 = 300$ K with the share $\eta_C$ of Carnot's efficiency.
- Between pulses refrigerator and $P_{base}$ go on, the pumps with a tenth of their power.

Derivatives in all eleven inputs give the error. Inputs differ between designs of one kind as in the table. Outside of the range the program says so and doubles the error.

| Input | Error | Range |
|---|---|---|
| multiplication | 5 % | 1 to 1.4 |
| efficiency $\eta$ | 5 % | 0.3 to 0.5 |
| plug power of the heating | 20 % | |
| pump power | 30 % | $f_p$ up to 0.1 |
| refrigerator: heat, $\eta_C$, each | 30 % | $\eta_C$ 0.1 to 0.3 |
| other consumers | 30 % | |

These are judgements from the spread of the designs below. They are not measured.

## Pulse of a tokamak

The ramp takes $\left[L_e + \mu_0R(l_i/2 + C_E)\right]I$ with the external inductance $L_e(a/R,\kappa)$ of Hirshman and Neilson [1] and Ejima's coefficient $C_E$. The vertical field that holds the plasma,

$$
B_v = \frac{\mu_0I}{4\pi R}\left(\ln\frac{8R}{a\sqrt{(1+\kappa^2)/2}} + \beta_p + \frac{l_i}2 - \frac32\right), \tag{2}
$$

brings the flux $M_v\,\pi R^2B_v$ with $M_v(a/R,\kappa)$ from [1]. What is left of the solenoid after losses for breakdown, heating and the end of the pulse, divided by the voltage, is the flat top.

The voltage is given, or follows from a stationary plasma with the same voltage on all ellipses, $I = (V/2\pi R)\int\sigma\,dA$, with the conductivity of Redl et al. and the trapped electrons of the
[bootstrap current](bootstrap-current.md).

| Quantity | Error | Range |
|---|---|---|
| external inductance | 3 %, doubled outside of the range | $a/R$ up to 0.5, $\kappa$ 1 to 2.2. Checked from 0.1 on |
| $l_i$, $C_E$ | 0.05, 25 % | |
| flux of the vertical field | 10 % | ellipse |
| voltage from profiles | next paragraph | $Z_{eff}$ from 1 on |

The error of the voltage follows from those of the plasma through the exact derivatives. They are entries of the input: 10 % in temperature and density, 20 % in the exponents of the profiles and in
$Z_{eff}$ unless given, a judgement for a plasma that does not exist yet. The model adds 3 %, by which the formula of the conductivity lies above [drift kinetics](verification-chain.md), the factor
$1/\sqrt{1-\epsilon^2}$ that the mean of $1/R$ over a surface leaves out, and the difference to half as many surfaces. At $Z_{eff}=1$ the voltage has no slope in $Z_{eff}$, it grows like $\sqrt{Z_{eff}-1}$: the slope
in the middle of the error counts. In the example 14 % come from the temperature, 15 % from $Z_{eff}$, 9 % from the profiles and 3 % from the model, 22 % together.

## Mass and cost

- Shells between two ellipses have the volume of Pappus' theorem. D shapes, ports and the divertor give an error of 25 %.
- The overnight cost per power is lognormal over the published estimates for magnetic confinement [2], dollars of 2018: first plant 11 400 $/kW with the factor 1.56 for one standard deviation, tenth plant
  5 760 and 1.40, mature technology 4 530 and 1.39.
- These numbers are for plants near 1000 MW. By the six-tenths rule the cost per power varies as $P^{-0.4}$. This factor widens the band and does not move the median.
- The cost of electricity returns the cost and the interest during construction in equal yearly rates, with 100 $/kW a year and 15 $/MWh for operation, the means of [2].

The cost depends on the net power alone. It cannot tell which of two designs is cheaper.

## Checks

| Check | Result |
|---|---|
| power of a plant of round numbers, added up by hand | exact |
| external inductance, flux of a vertical field against a perfectly conducting elliptic ring of 300 circles, seven shapes | 1.0 %, 1.3 %, error of the fit |
| derivatives of the voltage in all twelve inputs against differences | 1e-7 |
| conductivity of a uniform hydrogen plasma in a thin torus at 1 keV against the NRL formulary | 3 %, other Coulomb logarithm |
| shell between shifted ellipses against a sum over rings | 1e-5 |
| yearly rates pay back the debt | exact |
| cost of electricity of the first and the tenth plant against the medians of [2], 206.7 and 114.6 $/MWh | +1.3 %, +2.8 %, sum of medians instead of the median of sums |
| all derivatives against differences | 1e-6 |

## Comparison with other codes and designs

Table [`plant.csv`](../benchmarks/engineering/plant.csv), script `plant.py`. Inputs are those of the other side.

| Quantity | MILCA | Other | Deviation | Cause |
|---|---|---|---|---|
| [PROCESS](https://github.com/ukaea/PROCESS), tokamak: gross, net | 908.7, 398.8 MW | 908.9, 400.0 MW | 0.0, -0.3 % | surroundings of the refrigerator 300 instead of 293 K |
| PROCESS, Helias 5-B: gross, net | 1482.0, 1000.7 MW | 1481.3, 1000.0 MW | 0.1 % | 2 MW of heat booked elsewhere |
| PROCESS, flux of the ramp | 265.3 Wb | 265.3 Wb | 0.0 % | same formula |
| PROCESS, voltage | 0.0289 V | 0.0403 V | -28 % | two causes. Without the fall of the temperature outside of the pedestal the mean of MILCA's profile is 14.0 instead of 12.7 keV: with equal means 0.0336 V, -17 %. The rest is the mean temperature in PROCESS instead of a profile: with the mean everywhere MILCA gives 0.0410 V |
| [cfspopcon](https://github.com/cfs-energy/cfspopcon), voltage | 0.0289 V | 0.0440 V | -34 % | the same, and the trapped electrons of the edge everywhere |
| cfspopcon, external inductance, flux of the vertical field | 8.011 uH, 91.6 Wb | 8.011 uH, 91.0 Wb | 0.0, 0.6 % | it takes the vertical field from the slope of the inductance |
| PROCESS, closed blanket, closed shield | 1212, 1239 m^3 | 1339, 1127 m^3 | -9, +10 % | ellipse instead of its D shape |
| PROCESS, constructed cost, tokamak and Helias | 4.5, 11.4 | 8.7, 7.6 | -48, +49 % | its cost model of 1990 adds up parts, this one has the net power alone. In units of 10^9 dollars of different years |
| ITER with 17 MA, swing of all coils | 260 Wb | 283 Wb [3] | -8 % | open. The 10 Wb for cooling at the end, if they are in the published number, leave -4 % |
| ARC, gross and net | 283, 187 MW | 283, 190 MW [4] | 0, -2 % | efficiency of its heating is not given, here 0.4. Without pumps and refrigerator |
| ARIES-CS, heat in the coolant | 2917 MW | 2920 MW [5] | -0.1 % | |
| ARIES-CS, net with the pumps alone | 1071 MW | 1000 MW [6] | +7 % | refrigerator and other consumers are not published, 71 MW are left for them |
| DEMO1 of 2016, gross | 935 MW | 913 MW [7] | +2 % | multiplication and efficiency are not given, here 1.25 and 0.375 |
| ARIES-CS, cost of electricity | 117 (78 to 188) $/MWh | 78 $/MWh [6] | +50 % | inside of the band, dollars of 2004 |

- The powers of PROCESS check the sum alone: multiplication, efficiencies, pump power and the other consumers are taken from its output, for Helias 5-B also the refrigerator.
- Heat and gross power of ARC prove the sum alone: its multiplication of 1.34 comes from its published heat.
- The voltage has no comparison with a measurement. Two codes with a mean temperature agree with each other, which does not decide for them: the conductance is the integral of $T^{3/2}$ over the profile.

## Sources

1. S. P. Hirshman, G. H. Neilson, *External inductance of an axisymmetric plasma*, Phys. Fluids 29 (1986) 790. Coefficients read from PROCESS and cfspopcon (both MIT licence), and checked with the conducting ring.
2. S. Böhnlein, F. Böse, C. von Hirschhausen, C. Kemfert, A. Wimmers, *Too cheap to meter? A stochastic analysis of projected future fusion costs*, arXiv:2606.26536, table 1.
3. Y. Gribov et al., *ITER-FEAT scenarios and plasma position/shape control*, IAEA-CSP-8/C, ITERP/02, tables II and III.
4. B. N. Sorbom et al., *ARC*, Fusion Eng. Des. 100 (2015) 378, arXiv:1409.3540.
5. F. Najmabadi et al., *The ARIES-CS compact stellarator fusion power plant*, IAEA Fusion Energy Conference (2008).
6. L. El-Guebaly, *Nuclear performance and integration of ARIES-CS*, slides (2008), fti.neep.wisc.edu: multiplication, pumps, net power and cost of electricity.
7. M. Q. Tran et al., *EU DEMO heating and current drive*, IAEA FIP/P7-7 (2016), table I.
