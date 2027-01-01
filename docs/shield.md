# Tritium breeding and neutrons at the coils

Blanket and shield decide how close the coils may come: the blanket must breed more tritium than the plasma burns, and both must keep heat and fast neutrons from the superconductor. The model gives both for
three blankets and three shields from one set of Monte Carlo runs, with exact derivatives in the thicknesses and the coverage.

`device_engineering` ([input](../doc/user/device-engineering.md)) is the program with the namelist `&neutrons`, `milca_neutron_shield` the module. The load of the wall is that of uncollided neutrons and comes from
[neutron_load](neutron-load.md) for any tokamak or stellarator.

## Monte Carlo runs

[OpenMC](https://openmc.org) 0.16.0 with FENDL-3.1d follows neutrons and photons in an infinite cylinder: uniform D-T source of radius 2 m, first wall at 2.2 m, blanket of 20 to 120 cm, shield with vessel of 15
to 80 cm, winding pack of 60 cm. All layers are homogeneous. 270 cases with 500 000 neutrons each, weight windows that follow the expected attenuation.

| Layer | Volume |
|---|---|
| `lead_lithium` | 80 % PbLi with 90 % Li6, 12 % steel, 8 % helium |
| `ceramic` | 13 % Li4SiO4 pebbles with 60 % Li6, 48 % Be12Ti, 13 % steel, 26 % helium |
| `flibe` | 97 % Li2BeF4 with 90 % Li6, 3 % steel, no beryllium besides |
| `steel_water` | 60 % steel, 40 % water |
| `carbide_water` | 75 % tungsten carbide, 10 % steel, 15 % water |
| `titanium_hydride` | 90 % TiH2, 10 % steel |
| winding pack | 50 % steel, 20 % copper, 6 % Nb3Sn, 14 % epoxy with glass, 10 % helium |

## Formulas

Everything is per neutron of 14.08 MeV at the first wall, $b$ and $s$ are the thicknesses of blanket and shield.

- **Breeding.** A closed blanket breeds $T_1 = A_1(1-e^{-(b/\lambda_1)^{p_1}})$. Runs in which no neutron returns to the chamber give $T_0$ of the same form (`lead_lithium` up to 90 cm). If the share $c$ of the wall has a blanket, a neutron
  of the first flight finds it with the probability $c$, a returning one again with $c$, and a neutron that meets the rest is lost:

$$T = c\,T_0 + c^2\,(T_1 - T_0). \tag{1}$$

- **Energy** over the neutron power: $M = M_\infty + M_1e^{-b/\lambda}$. It is the multiplication of the [power balance](power-plant.md).
- **Coil.** Heat of its first 5 cm per volume, heat of the whole coil per area of the wall and flux above 0.1 MeV follow $\ln q = c_1 + c_2b + c_3s + c_4b^2 + c_5s^2 + c_6bs$, with the spreading of the cylinder
  taken out, so for a plane wall.

Limits by default: 1e19 n/cm^2 above 0.1 MeV and 2 mW/cm^3, those of ARIES-CS [1]. The dose of the insulation is not calculated: it needs the heat of the epoxy apart from that of the metals.

## Errors

| Quantity | Error | Reason |
|---|---|---|
| breeding | 5 % and $0.35(1-c)$ | ribs and gaps of real blankets, by judgement. The second term was set after the largest deviation of (1) from the torus below, so the torus does not test it |
| multiplication | 4 to 5 % | fit, chamber walls |
| heat and flux at the coil | factor 1.35 with the error of the fit: 3 to 20 %, for the flux behind lead-lithium 36 to 42 % | fit at a thickness that it has not seen. Homogeneous layers and a plane wall, by judgement |

Outside of the thicknesses above, or below 1e-6 of the value at the wall, the program says so and the error grows with the distance. Gaps and ducts let neutrons stream past the shield. They are not in the model and can
raise the values at the coil by orders of magnitude.

## Checks

| Check | Result |
|---|---|
| closed elliptic torus with 50 and 80 cm of each blanket in OpenMC, $R = 9$ m, $a = 2.9$ m, $\kappa = 1.65$ | -1.8 to -0.1 % |
| the same with a divertor without blanket that receives 22 % of the neutrons | `lead_lithium` +1.5, +3.1 %, `ceramic` -3.3, -2.8 %, `flibe` -7.6, -7.4 % |
| heat and flux at one point of the cylinder with units by hand | 0.3, 0.7 % |
| all derivatives against differences | 1e-6 |
| burned tritium by Avogadro's number | 1e-5 |

No coefficient of the breeding is fitted to the torus. Breeding in proportion to the coverage would be 21 % too high for `lead_lithium`, 9 % for `ceramic` and 3 % for `flibe`. In `flibe` neutrons that the water of the divertor slowed down
probably still breed, which (1) leaves out. This was not tested by a run of its own.

## Comparison with PROCESS and published designs

Table [`neutrons.csv`](../benchmarks/engineering/neutrons.csv), script `neutrons.py`.

| Quantity | MILCA | Other | Deviation | Cause |
|---|---|---|---|---|
| ceramic blanket for a tenth of the heat of the coil | 32.2 cm | PROCESS 32.5 cm | -1 % | |
| tungsten carbide shield for a tenth | 13.6 cm | PROCESS 15.3 cm | -11 % | open. 15 instead of 13 % water, centre post of a spherical tokamak there |
| shield for a tenth, by its mass | 0.94 t/m^2 | PROCESS 3.95 t/m^2 | factor 4 | open. Its fit has one value for every shield. Steel without water attenuates less, which may explain it, but was not run |
| ARIES-CS, multiplication | 1.175 | 1.16 [1] | 1 % | |
| ARIES-CS, fast fluence of its full blanket in 40 years | 0.28 of the limit | below the limit | | consistent, 35 cm of manifolds left out |
| ARC, fast fluence after 9 years | 4.8e18 to 1.2e19 n/cm^2 | 3e18 n/cm^2 [2] | factor 1.6 to 4 | undecided: 78 cm are shared by FLiBe and hydride, the share is not given, and the load at the inner side is below the mean used here |

- No second neutron transport in MILCA checks this one. The ladder rests on OpenMC alone.
- The published 13.7 kW in the coils of ITER are not compared, because it has no breeding blanket.

## Sources

1. L. El-Guebaly, *Nuclear performance and integration of ARIES-CS*, slides (2008), fti.neep.wisc.edu.
2. B. N. Sorbom et al., *ARC*, Fusion Eng. Des. 100 (2015) 378, arXiv:1409.3540.
3. P. K. Romano et al., *OpenMC: a state-of-the-art Monte Carlo code for research and development*, Ann. Nucl. Energy 82 (2015) 90. MIT licence.
4. FENDL-3.1d, IAEA Nuclear Data Section, in the format of OpenMC from github.com/openmc-data-storage/FENDL-3.1d.
5. [PROCESS](https://github.com/ukaea/PROCESS) (MIT licence), `hcpb.py`.
