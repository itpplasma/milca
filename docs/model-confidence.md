# Confidence in the physics models

Evidence for each model of the [graph of plasma models](model-graph.md), from published sources. It concerns the
model. Whether a code solves it correctly is a separate question, for MILCA the [benchmark atlas](benchmarks.md).

## Use

The table decides which models deserve human time and computing time, in optimisation, prediction and reconstruction.

| Confidence | Use of the model |
|---|---|
| high | one value with its error band |
| medium | one value, with a band that contains the measured scatter of the model and the spread from its free inputs |
| low, open | a range between limits that hold without the uncertain mechanism, or the spread of competing models. Never a single tuned value |
| none | no use in a prediction |

A costly calculation is worth it only if it narrows the range of the quantity that is decided on. In an optimisation with
its small budget per evaluation, ranges from cheap limits replace such calculations, and a design is judged by the
unfavourable end. Finer models follow for the few remaining designs. In a reconstruction the same range enters as model
uncertainty beside that of the measurements.

Every result states four contributions separately: numerics, model, inputs and statistics. An unknown contribution is
named as unknown, not set to zero.

## Scale

| Experiment | Meaning |
|---|---|
| X0 | no measurement |
| X1 | trend or order of magnitude |
| X2 | numbers agree after inputs were fitted or chosen |
| X3 | numbers agree with independently measured inputs, one device or system |
| X4 | as X3 on several devices, or by independent methods |
| ? | no source read yet |

A minus sign marks a published disagreement.

| Accuracy | Model against reality, one standard deviation |
|---|---|
| A | 1 % or better |
| B | 5 % |
| C | 20 % |
| D | factor 2 |
| E | order of magnitude |
| ? | unknown |

An asterisk marks a judgement from the source, without a printed statistic. In a chain of models the errors propagate with
the logarithmic sensitivities \(A_{ij}=\partial\ln x_i/\partial\ln x_j\) as \(\delta\ln x=(1-A)^{-1}e\), \(e_i\) the error of the model
for \(x_i\), feedback included.

| Freedom | Meaning |
|---|---|
| F0 | no free parameter |
| F1 | constants fixed once, elsewhere |
| F2 | inputs whose measurement error changes the result by a factor of about 2 |
| F3 | coefficients fitted to the kind of data they are compared with |

| Cost | One evaluation |
|---|---|
| C0 | formula |
| C1 | equations in one dimension |
| C2 | field in two dimensions, or a linear problem per toroidal mode |
| C3 | field in three dimensions, or a distribution on one flux surface |
| C4 | time evolution in three dimensions |
| C5 | time evolution in five or six dimensions |

The confidence follows from these grades:

| Confidence | Rule |
|---|---|
| high | X3 or X4 with F0 or F1, no disagreement |
| medium | X3 or X4 with F2 or F3, or X2 |
| low | X1, or a disagreement in the quantity of interest |
| open | no source read yet |
| none | X0 |

Agreement with an experiment is weak evidence where the result is sensitive. The torque of a non-axisymmetric field
grows as the square of the field, so a wrong factor of 2 in the torque equals an error of 41 % in the field inside the
plasma, which is rarely measured that well. Such a model needs a comparison between codes at equal field first.

## Magnetohydrodynamics

| Model | Experiment | Accuracy | Freedom | Cost | Confidence | Evidence |
|---|---|---|---|---|---|---|
| vacuum field of coils | X3 | A | F0 | C0 | high | W7-X flux surfaces, deviations below 1e-5 [1] |
| axisymmetric equilibrium | X2 | C* | F2 | C2 | medium | profiles are fitted to magnetic data [2]. On COMPASS about 400 discharges show a systematic error of the separatrix, reduced by corrected sensor positions [3] |
| nested 3D equilibrium | X3 | C* | F2 | C3 | medium | W7-AS X-ray data at high pressure [4], displacements in ASDEX Upgrade [5] |
| ideal response to external 3D fields | X4 | C* | F1 | C2 | high | several tokamaks for n = 1, fails close to the ideal limit without a wall [6]. Linear theory breaks down at perturbations below 1e-3 in places [7] |
| tearing modes, island width | X2 | D* | F3 | C2 to C4 | medium | saturated width from theory equal to simulation [8], threshold of neoclassical modes fitted to experiments [9] |
| penetration of error fields | X4 | D* | F3 | C0 to C4 | medium | n = 2 threshold fitted to three devices, exponent of the size not settled [10] |
| equilibria with islands | X1 − | D* | F2 | C3 | low | islands in LHD shrink or grow with pressure and collisionality [11], more than magnetohydrodynamics alone describes. Relaxed states describe the helical core of a reversed-field pinch [12] |
| edge stability limits | X4 | C | F3 | C2 | medium | pedestal height of EPED1 1.03 ± 0.13 of the measurement [13] |
| ideal pressure limit of stellarators | X1 | D* | F1 | C3 | low | W7-AS reached 3.4 %, no limit found in the accessible range [4] |
| extended MHD, reconnection | X2 | D* | F2 | C4 | medium | Hall currents and thickness of the layer measured [14] |

## Kinetics and transport

| Model | Experiment | Accuracy | Freedom | Cost | Confidence | Evidence |
|---|---|---|---|---|---|---|
| Coulomb collisions, resistivity | X4 | C | F1 | C0 | high | transverse resistivity within 30 % [15], parallel conductivity of tokamaks [16] |
| neoclassical parallel transport, bootstrap current | X4 | C* | F1 | C0 to C3 | high | W7-X between −7 and 17 kA within the uncertainties [17], tokamaks [16]. In HSX only the trend [18] |
| neoclassical perpendicular transport | X2 | C* | F1 | C3 | medium | reduced losses of W7-X shown indirectly [19]. A lower bound of the flux, turbulence dominates in most plasmas [16, 20] |
| torque of non-axisymmetric fields | X2 − | D | F2 | C3 | low | agreement claimed in NSTX [21]. In JET a factor 4 below the measurement, 2 with another displacement [22]. The resonance peaks appear in KSTAR [23]. Codes agree in a benchmark [24] |
| gyrokinetics, tokamak core | X4 | C* | F2 | C5 | medium | fluxes agree within the error of the gradients [25, 26] |
| quasilinear and gyrofluid fluxes | X4 | C | F3 | C1 | medium | temperatures in DIII-D: offset below 10 %, scatter below 15 % [27]. 50 discharges of ASDEX Upgrade predicted better than by scaling laws [28] |
| gyrokinetics, stellarators | ? | ? | F2 | C5 | open | W7-X: transport about 10 times neoclassical with gas fuelling, 2 times after pellets [20] |
| turbulence at the edge | X1 − | D* | F3 | C4 | low | TCV-X21: good at the midplane, poor at the divertor, sources adjusted [29] |
| Alfvén eigenmodes | X3 | C* | F2 | C2 to C3 | medium | mode structure in DIII-D [30] |
| confinement scaling of tokamaks | X4 | C | F3 | C0 | medium | IPB98(y,2) against 50 discharges of ASDEX Upgrade: mean error 22 %, integrated modelling 5.8 % [28]. Database, exponents and their uncertainty [31, 43]. [Own fit](scaling-laws.md): 21 % on a device left out |
| confinement scaling of stellarators | X4 | C | F3 | C0 | medium | scatter 0.09 in log10, 23 %, over five devices, also describes tokamaks in L-mode [44]. ISS04 needs a factor per configuration [45], other fits do not [33] |
| density limit | X4 | C* | F3 | C0 | medium | similar in all devices [32], predicted better by the collisionality of the edge [46] |
| surrogates of turbulent fluxes | X2 | C* | F3 | C0 | medium | three JET discharges, limited by the parent model [34] |

## Outside plasma confinement

| Model | Experiment | Accuracy | Freedom | Confidence | Evidence |
|---|---|---|---|---|---|
| QED | X4 | A | F0 | high | magnetic moment of the electron to 1e-12 [35] |
| QCD | X4 | B* | F0 | high | hadron masses from the lattice [36] |
| quark-gluon hydrodynamics | X2 | D* | F2 | medium | viscosity inferred from the flow it describes [37] |
| nuclear reaction rates | X4 | B* | F1 | high | evaluated cross sections with uncertainties [38, 39] |
| general relativity, post-Newtonian | X4 | A | F0 | high | decay of binary pulsars below 0.5 % [40] |
| modified gravity | X2 | C* | F1 | medium | one fitted acceleration for galaxies [41]. Dark matter fits the microwave background [42] |
| grand unification, quantum gravity, strings | X0 | ? | F3 | none | |

All other nodes of the graph are open: thermal field theory, QED kinetics, electroweak rates, radiation, few-body and
many-electron models, kinetic hierarchies, self-gravitating systems, reacting plasmas, circuit models and the trivial limits.

## Sensitivity and measurement

| Model | Input that decides | Effect | Measured to |
|---|---|---|---|
| island width | resonant flux \(\psi\) | \(w\propto\sqrt{\psi}\) | vacuum part to 1e-5 of the field in W7-X [1], plasma part not measured directly |
| position of a resonance | transform \(\iota\) | \(\delta r=-\delta\iota/\iota'\), large at low shear | set by the unmeasured bootstrap and driven current |
| torque of 3D fields | field in the plasma, \(E_r\) | square of the field, resonances in \(E_r\) | field inside not measured directly |
| turbulent flux | gradients of temperature and density | steep above a critical gradient | derivative of a fitted profile |
| response near a limit | distance to marginal stability | diverges at the limit | profiles of current and pressure |

Predicting profiles at given sources is the stable direction for turbulence: a steep flux gives a small error in the
gradient. Predicting the flux at given profiles is the sensitive one.

## Extensions beyond the state of the art

| Model | Extension |
|---|---|
| nested equilibria | range between shielded and reconnected resonances with every result, then islands with profiles of their own |
| bootstrap current | drift kinetics on states with islands in the equilibrium loop |
| torque of 3D fields | field, orbits and \(E_r\) solved together, with the derivative of the torque in all inputs |
| tearing threshold | rotation of narrow islands from their force balance and turbulent diffusion across them, the two inputs that decide the threshold in the [drift kinetics](island-kinetics.md) |
| turbulence | quasilinear fluxes for stellarators and around islands with error bars from the nonlinear runs |
| transport | profiles, current and equilibrium in one Newton solve with derivatives |
| edge | uncertainty of sources and boundary conditions carried to the target |

## Codes

Open-source codes may be read, run and compared. Codes without an open licence are never opened. Of them only
publications are used.

| Topic | Open source, licence |
|---|---|
| nested equilibrium | [VMEC++](https://github.com/proximafusion/vmecpp) MIT, [STELLOPT](https://github.com/PrincetonUniversity/STELLOPT) MIT, [DESC](https://github.com/PlasmaControl/DESC) MIT, [GVEC](https://github.com/gvec-group/gvec) MIT, [VMEX](https://github.com/uwplasma/VMEX) MIT |
| islands, relaxed states | [SPEC](https://github.com/PrincetonUniversity/SPEC) MIT, [SPECTRE](https://gitlab.com/spectre-eq/spectre) MIT, [SIESTA](https://github.com/ORNL-Fusion/SIESTA) MIT |
| axisymmetric equilibrium | [FreeGS](https://github.com/freegs-plasma/freegs) LGPL-3, [OpenFUSIONToolkit](https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit) LGPL-3 |
| MHD evolution, stability | [M3D-C1](https://github.com/PrincetonUniversity/M3DC1) BSD type, TERPSICHORE 1.2 ([copy](https://github.com/krystophny/terpsichore)) Apache-2 |
| neoclassical | [SFINCS](https://github.com/landreman/sfincs) BSD-2, [NEO-2](https://github.com/itpplasma/NEO-2) MIT, [NEO-RT](https://github.com/itpplasma/NEO-RT) MIT |
| resonant layer | [KAMEL](https://github.com/itpplasma/KAMEL) MIT, [MEPHIT](https://github.com/itpplasma/MEPHIT) MIT |
| turbulence | [GACODE](https://github.com/gafusion/gacode) GPL-3, [QuaLiKiz](https://github.com/QuaLiKiz-group/QuaLiKiz) CeCILL 2.1, [BOUT++](https://github.com/boutproject/BOUT-dev) LGPL-3 |
| transport | [TORAX](https://github.com/google-deepmind/torax) Apache-2, [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl) Apache-2, [Aurora](https://github.com/fsciortino/Aurora) MIT |
| edge, fluid plasma | [B2.5](https://github.com/iterorganization/B2.5) EUPL-1.2, [SOLPS-ITER](https://github.com/iterorganization/SOLPS-ITER) EUPL-1.1 without EIRENE, [UEDGE](https://github.com/LLNL/UEDGE) LGPL-2.1, [Hermes-3](https://github.com/boutproject/hermes-3) GPL-3, [SD1D](https://github.com/boutproject/SD1D) GPL-3, [extended-lengyel](https://github.com/cfs-energy/extended-lengyel) MIT |
| edge, turbulence | [GRILLIX](https://gitlab.mpcdf.mpg.de/phoenix-public/grillix) GPL-3 or later, [FELTOR](https://github.com/feltor-dev/feltor) MIT, [DRBX](https://github.com/uwplasma/DRBX) MIT |
| edge, kinetic plasma | [GENE-X](https://gitlab.mpcdf.mpg.de/phoenix-public/genex) MPL-2, [Gkeyll](https://github.com/gkeyllorg/gkeyll) MIT, [ReMKiT1D](https://github.com/ukaea/ReMKiT1D) GPL-3 |
| edge, neutral atoms | [DEGAS2](https://github.com/gjwilkie/degas2) BSD-3 type, [KN1DPy](https://github.com/PlasmaFAIR/KN1DPy) LGPL-3, [VANTAGE-Reactions](https://github.com/UKAEA-Edge-Code/VANTAGE-Reactions) MIT |
| orbits | [GORILLA](https://github.com/itpplasma/GORILLA) MIT, [GORILLA_APPLETS](https://github.com/itpplasma/GORILLA_APPLETS) MIT, [SIMPLE](https://github.com/itpplasma/SIMPLE) MIT |
| coils, reconstruction | [SIMSOPT](https://github.com/hiddenSymmetries/simsopt) MIT, [V3FIT](https://github.com/cianciosa/V3FIT) MIT, [TIAGO](https://github.com/itpplasma/tiago) MIT |

Publications only: CAS3D, CASTOR3D, GENE, HINT, PIES and MARS-F/K/Q, and
[MONKES](https://github.com/f0uriest/monkes), whose repository has no licence file.
[GPEC](https://github.com/PrincetonUniversity/GPEC) has none either (27 December 2026).

Of the edge codes, EMC3, GBS, SOLEDGE3X and XGC enter through publications only (30 December 2026). So do
[EIRENE](https://github.com/iterorganization/EIRENE), whose source is public under CC BY-NC-ND 4.0 or a non-commercial
licence of Forschungszentrum Jülich, and [GEMX](https://github.com/UCBoulder/GEMX), which has no licence file.

| Data | Terms |
|---|---|
| [TCV-X21](https://github.com/SPCData/TCV-X21) | measurements and simulations CC BY 4.0, with citation |
| [FAIR-MAST](https://github.com/ukaea/fair-mast) | CC BY-SA 4.0 |
| [CollisionDB](https://db-amdis.org/collisiondb), [pwiDB](https://db-amdis.org/pwidb) | CC BY 4.0 |
| [OPEN-ADAS](https://open.adas.ac.uk) | own use, no redistribution, so files are never committed |

## Sources

Read in part or in full: F. Abstract only: A.

1. Pedersen 2016, [10.1038/ncomms13493](https://doi.org/10.1038/ncomms13493), F
2. Lao 1985, [10.1088/0029-5515/25/11/007](https://doi.org/10.1088/0029-5515/25/11/007), A
3. COMPASS 2019, [10.1088/1748-0221/14/11/C11020](https://doi.org/10.1088/1748-0221/14/11/C11020), A
4. W7-AS 2003, [10.1088/0741-3335/45/12a/019](https://doi.org/10.1088/0741-3335/45/12a/019), F
5. ASDEX Upgrade 2016, [10.1088/0741-3335/58/11/114004](https://doi.org/10.1088/0741-3335/58/11/114004), F
6. King 2015, [10.1063/1.4923017](https://doi.org/10.1063/1.4923017), A
7. Turnbull 2013, [10.1063/1.4805087](https://doi.org/10.1063/1.4805087), F
8. tearing saturation 2020, [10.1063/5.0009110](https://doi.org/10.1063/5.0009110), A
9. La Haye 2006, [10.1063/1.2180747](https://doi.org/10.1063/1.2180747), A
10. Logan 2020, [10.1088/1741-4326/ab94f8](https://doi.org/10.1088/1741-4326/ab94f8), F
11. LHD 2008, [10.1088/0029-5515/48/7/075010](https://doi.org/10.1088/0029-5515/48/7/075010), F
12. Dennis 2013, [10.1103/physrevlett.111.055003](https://doi.org/10.1103/physrevlett.111.055003), A
13. Snyder 2011, [10.1088/0029-5515/51/10/103016](https://doi.org/10.1088/0029-5515/51/10/103016), F
14. Yamada 2010, [10.1103/revmodphys.82.603](https://doi.org/10.1103/revmodphys.82.603), A
15. resistivity 2002, [10.1063/1.1528612](https://doi.org/10.1063/1.1528612), A
16. tokamak neoclassics 1995, [10.1088/0741-3335/37/11/003](https://doi.org/10.1088/0741-3335/37/11/003), A
17. W7-X bootstrap current 2021, [10.1088/1741-4326/abd61a](https://doi.org/10.1088/1741-4326/abd61a), F
18. HSX 2014, [10.1063/1.4895899](https://doi.org/10.1063/1.4895899), F
19. Beidler 2021, [10.1038/s41586-021-03687-w](https://doi.org/10.1038/s41586-021-03687-w), A
20. W7-X pellets 2020, [10.1088/1741-4326/ab7867](https://doi.org/10.1088/1741-4326/ab7867), A
21. Zhu 2006, [10.1103/PhysRevLett.96.225002](https://doi.org/10.1103/PhysRevLett.96.225002), F
22. Sun 2012, [10.1088/0029-5515/52/8/083007](https://doi.org/10.1088/0029-5515/52/8/083007), F
23. Park 2013, [10.1103/PhysRevLett.111.095002](https://doi.org/10.1103/PhysRevLett.111.095002), F
24. Wang 2014, [10.1063/1.4869251](https://doi.org/10.1063/1.4869251), F
25. White 2019, [10.1017/S0022377818001253](https://doi.org/10.1017/S0022377818001253), F
26. GENE and ASDEX Upgrade 2025, [10.1038/s41467-025-56997-2](https://doi.org/10.1038/s41467-025-56997-2), F
27. DIII-D 2013, [10.1088/0029-5515/53/8/083027](https://doi.org/10.1088/0029-5515/53/8/083027), F
28. Luda 2021, [10.1088/1741-4326/ac3293](https://doi.org/10.1088/1741-4326/ac3293), F
29. TCV-X21 2022, [10.1088/1741-4326/ac4cde](https://doi.org/10.1088/1741-4326/ac4cde), F
30. Van Zeeland 2006, [10.1103/physrevlett.97.135001](https://doi.org/10.1103/physrevlett.97.135001), A
31. ITER physics basis, ch. 2, 1999, [10.1088/0029-5515/39/12/302](https://doi.org/10.1088/0029-5515/39/12/302), A
32. Greenwald 2002, [10.1088/0741-3335/44/8/201](https://doi.org/10.1088/0741-3335/44/8/201), A
33. stellarator scaling 2021, [10.1088/1741-4326/ac0cbb](https://doi.org/10.1088/1741-4326/ac0cbb), A
34. van de Plassche 2020, [10.1063/1.5134126](https://doi.org/10.1063/1.5134126), A
35. electron moment 2023, [10.1103/physrevlett.130.071801](https://doi.org/10.1103/physrevlett.130.071801), A
36. hadron masses 2008, [10.1126/science.1163233](https://doi.org/10.1126/science.1163233), A
37. Heinz and Snellings 2013, [10.1146/annurev-nucl-102212-170540](https://doi.org/10.1146/annurev-nucl-102212-170540), A
38. Adelberger 2011, [10.1103/revmodphys.83.195](https://doi.org/10.1103/revmodphys.83.195), A
39. Bosch and Hale 1992, [10.1088/0029-5515/32/4/i07](https://doi.org/10.1088/0029-5515/32/4/i07), A
40. Will 2014, [10.12942/lrr-2014-4](https://doi.org/10.12942/lrr-2014-4), A
41. Famaey and McGaugh 2012, [10.12942/lrr-2012-10](https://doi.org/10.12942/lrr-2012-10), A
42. Planck 2018, [10.1051/0004-6361/201833910](https://doi.org/10.1051/0004-6361/201833910), A
43. ITPA database 2021, [10.1088/1741-4326/abdb91](https://doi.org/10.1088/1741-4326/abdb91), F
44. Stroth 1996, [10.1088/0029-5515/36/8/I11](https://doi.org/10.1088/0029-5515/36/8/I11), F
45. ISS04, 2005, [10.1088/0029-5515/45/12/024](https://doi.org/10.1088/0029-5515/45/12/024), A
46. density limit 2025, [10.1088/1741-4326/ad90f0](https://doi.org/10.1088/1741-4326/ad90f0), F
