# Loads of wall and divertor in 3D

Monte Carlo of test particles from the magnetic axis to a triangulated wall, for tokamaks, stellarators and every divertor or limiter
([F10](prediction-roadmap.md#fusion-power-of-tokamaks-and-stellarators)). The field is a function of space
([fields and targets](edge-divertor.md)). Nested surfaces, symmetry and a separatrix are not needed.

| Module | Content |
|---|---|
| `milca_edge_orbit` | motion of one particle over a step, shared with the [thermal ions](edge-divertor.md#monte-carlo) |
| `milca_plasma_mc` | history of a particle: motion, collisions, charge, wall response, tallies |
| `milca_boozer_mc`, program `alpha_orbits` | fast ions between the axis and the last closed surface in Boozer angles |
| `milca_edge_cells` | cells for volume sources and for the exchange with the plasma |

## Motion

| State | Equation | Step |
|---|---|---|
| atom | straight line | to the next event or triangle |
| guiding centre | (8), (9) of [edge divertor](edge-divertor.md#monte-carlo) | RK4 at fixed \(\mu\) |
| fluid particle, `d_parallel` \(=D_\parallel\) | \((u_\parallel+D_\parallel\nabla\cdot\mathbf b)h+(2D_\parallel h)^{1/2}n_0\) along the field line | RK4 on the line in pieces that turn by at most 0.1, no collisions |
| ion near a wall | \(m\dot{\mathbf v}=Ze(\mathbf E+\mathbf v\times\mathbf B)\) | exact in the field at the middle of 1/64 of a gyration |

An alpha particle of 3.5 MeV gyrates with 5 cm at 5 T, more than the shadow of a tile. A guiding centre
\(\mathbf X=\mathbf x+m\,\mathbf v\times\mathbf B/(ZeB^2)\) whose ring of radius \(1.1\,\rho\) meets the wall is therefore followed as a particle, with a random gyration
angle, until it hits or its ring is clear after a full gyration. The impact has the place, energy and angle of the particle.

### Sheath

In front of a floating wall a particle feels, at the distance \(d\) from the closest triangle with normal \(\hat{\mathbf n}\) [3],

\[ \frac{e\Phi}{T_e}=-V_c\,e^{-d/l}-(V-V_c)\,e^{-d/2\lambda_D},\qquad V_c=\min\bigl(-\ln|\mathbf b\cdot\hat{\mathbf n}|,V\bigr),\qquad
l=\frac{\sqrt{(T_e+T_i)/m_i}}{\omega_{ci}}, \tag{4} \]

\(V=2.84\) for deuterium with \(T_i=T_e\). \(V_c\) accelerates the flow to the sound speed along the normal. Densities follow \(n\,e^{e\Phi/T_e}\).
Steps are at most a tenth of the distance to the wall, plus a tenth of the decay length.

## Confined region

On closed surfaces a fast ion needs the field in Boozer angles only. With \(r=\sqrt s\), \(u=mv_\parallel/(ZeB)\), \(w=\mu/(Ze)\), \(\chi'=\iota\) and the covariant components
\(\mathbf B=K\nabla\psi+I\nabla\theta+G\nabla\zeta\) the Lagrangian of the guiding centre over \(Ze\) is

\[ L=uK\dot\psi+(\psi+uI)\dot\theta+(uG-\chi)\dot\zeta-\frac{Ze}{2m}u^2B^2-wB. \tag{11} \]

\(K\) grows with the pressure. It leaves the radial drift unchanged and turns the poloidal one, by 5 % of the drift in an ellipse with 3 % beta on the axis.
FortSym derives the drift and proves its Euler-Lagrange equations and the conservation of energy (`boozer_drift`).

- \(B\) and \(K\) are one spline over \((r,\theta,\zeta)\). Below \(s=0.05\) each harmonic \(m\) in \(\theta\) is \(r^m\) times a cubic in \(s\) fitted outside, the axis treatment of libneo.
- Steps of Dormand and Prince's 5(4) pair in \((r\cos\theta,r\sin\theta,\zeta,u)\) with a given error per step, for 32 particles at once.
- Collisions by (1) after one step of the orbit in 32 on average and after 0.2 % of the collision time at most, without the shift (8) of the centre. A step of the time \(h\) is followed by collisions with the
  chance \(p\) and then for the time \(h/p\), in the plasma of a random place of the step. Every place so gets its time whatever \(p\) depends on.
- Births follow a rate over \(r\) and the volume \(\propto1/B^2\) on each surface. A particle at \(s=1\) is lost. One run gives the loss at every time.
- Time and place of a loss lie on the cubic through both ends of the last step with their rates.

`alpha_orbits INPUT` takes a VMEC file, density, temperature and births ([input](../examples/alpha-orbits/aries-cs.nml)). A particle of ARIES-CS costs 0.2 s on one core until it is slowed down, 50 s with the
orbits in space.

Keys for the comparison with other codes, particle by particle ([births, runs and results](https://github.com/itpplasma/simple-benchmark), not public yet):

| Key of `&alpha` | Effect |
|---|---|
| `births_file` | births as lines \(s,\theta,\zeta,v_\parallel/v\) in Boozer angles, \(\theta\) and \(\zeta\) in the directions of the file |
| `markers_file` | time, energy, \(s\), Boozer angles and place in space at the end of each particle |
| `control%collisions = F`, `control%edge`, `control%tolerance` | no collisions, \(s\) of the loss, error per step |
| `control%integrator = 'midpoint'` | [symplectic steps](markers.md#symplectic-steps), for orbits without collisions 2 to 3 times as fast on the CPU, 2.5 to 4 times on the card |
| `radial = F` | without \(K\), the equations of FIRM3D, ESSOS and SIMPLE in Boozer angles |
| `own_lambda = T`, `most_deviation` | field of the file with its [radial current](stability-flux-coordinates.md), and the variation of \(G\) and \(I\) on a surface that is accepted |
| `strength_file` | \(B\) from a file of booz_xform, the field of these codes |

### Fast measures of the losses

Measures that need wells along a field line only, on one surface (`wells_eps_eff BC R0 B0 TURNS S...`): the [effective ripple](alfven.md) and the measure of Nemov et al. in the form of [7],

\[ \Gamma_c=\frac{\pi}{4\sqrt2}\,\frac{\int d\lambda\sum_w\tfrac12v\tau_w\gamma_{c,w}^2}{\int dl/B},\qquad
\gamma_c=\frac2\pi\arctan\left|\frac{\langle\dot s\rangle}{\langle\dot\alpha\rangle}\right|,\qquad \alpha=\theta-\iota\zeta, \tag{12} \]

with the bounce time \(\tau_w\) and the bounce averages of the drifts in the well \(w\) at the pitch \(\lambda=v_\perp^2/(v^2B)\). The part of \(\dot\alpha\) from the shear counts
from the middle of the well. `wells_eps_eff` takes 256 levels of \(B\) in each of 12 panels and 64 points per field period. It prints both measures with a numerical error, the sum of the changes with half the turns, half the levels of \(B\) and half the points. It is no bound: 60 turns leave up to 0.6 % in the [effective ripple](../benchmarks/effective-ripple) and 3 % in \(\Gamma_c\), and much more next to a low rational, which the program reports.

Over 14 equilibria the rank correlation with the loss within 1 s in SIMPLE is 0.66 for \(\Gamma_c\) and 0.71 for the effective ripple, each with an error of about 0.2, the same with 60 turns and 16 levels as with 480 turns and 256 levels. Neither replaces the orbits: \(\Gamma_c=0.12\) goes with a loss of 9 % in one quasi-isodynamic field and 0.10 with 46 % in another.

## Collisions

On electrons and every ion species \(b\) with a Maxwellian of density \(n_b\), temperature \(T\) and flow \(u_\parallel\), per step \(h\) with \(\mathbf u=\mathbf v-u_\parallel\mathbf b\),
\(x=u/v_b\), \(v_b^2=2T/m_b\):

\[ \Delta\mathbf v=\sum_b\frac{\Gamma_b a_b}{v_b^2}\hat{\mathbf u}\,h
+\Bigl(2h\sum_b\frac{\Gamma_bD_{\parallel b}}{v_b}\Bigr)^{1/2}n_1\hat{\mathbf u}
+\Bigl(2h\sum_b\frac{\Gamma_bD_{\perp b}}{v_b}\Bigr)^{1/2}(n_2\mathbf e_1+n_3\mathbf e_2), \tag{1} \]

\[ \Gamma_b=\frac{Z^2Z_b^2e^4n_b\ln\Lambda}{4\pi\varepsilon_0^2m^2},\qquad a_b=-\Bigl(1+\frac m{m_b}\Bigr)2G(x),\qquad D_{\parallel b}=\frac{G(x)}x,\qquad
D_{\perp b}=\frac{\operatorname{erf}x-G(x)}{2x}, \tag{2} \]

with normal deviates \(n_i\) and the Chandrasekhar function \(G\). The Coulomb logarithm follows from the local plasma, for each species and speed, with the reduced mass \(m_r\):

\[ \ln\Lambda=\max\Bigl[1,\,\min\Bigl(\ln\frac{4\pi\varepsilon_0m_r(u^2+v_b^2)}{|ZZ_b|e^2k},\ \ln\frac{2m_r(u^2+v_b^2)^{1/2}}{\hbar k}\Bigr)\Bigr],\qquad
k^2=\frac{e^2n_e}{\varepsilon_0T}\Bigl(1+\sum_i\frac{n_i}{n_e}Z_i^2\Bigr). \tag{10} \]

Because it depends on \(u\), \(\tfrac{\Gamma_bD_{\parallel b}}{v_b}\,\partial_u\ln\ln\Lambda\) adds to the drift, so that a Maxwellian stays one.

While the deflection in a step is below 0.3 rad, the last term turns \(\hat{\mathbf u}\) by the angle
\((2h\sum_b\Gamma_bD_{\perp b}/v_b)^{1/2}|(n_2,n_3)|/u\) at a fixed speed. The straight step would add the square of this angle to the energy. The momentum \(-m\Delta\mathbf v\cdot\mathbf b\) and the energy that the plasma receives are summed per cell.
Impurities add the [thermal forces](edge-impurities.md#parallel-forces).
The module `milca_edge_test_collisions` with (1) and (2) is also the operator of the [slab, the torus](edge-wall-loads.md) and the [kinetic impurities along a line](edge-impurities.md).

A collision leaves the particle at its place and turns its velocity, so the guiding centre moves by

\[ \Delta\mathbf X=\frac m{ZeB}\,\Delta\mathbf v\times\mathbf b. \tag{8} \]

These steps are the classical diffusion.

A prescribed diffusion across the field, \(\partial_tn=\nabla\cdot(D(1-\mathbf b\mathbf b)\cdot\nabla n)\), is a random step in both directions \(\mathbf e_i\) perpendicular to \(\mathbf b\) and a drift,

\[ \Delta\mathbf x=(2Dh)^{1/2}(n_1\mathbf e_1+n_2\mathbf e_2)-D\,\nabla\cdot(\mathbf b\mathbf b)\,h,\qquad
\nabla\cdot(\mathbf b\mathbf b)=\mathbf b\cdot\nabla\mathbf b+\mathbf b\,\nabla\cdot\mathbf b. \tag{6} \]

In a torus the drift is \(D/R\) outwards. Without it a uniform density would not stay uniform.

## Loads by cause

`edge_divertor --config CASE` with a group `&loads` writes for each strip of the wall and each cause the power, its standard error, the particle flux, the mean energy and
cosine at impact and the sputtered atoms (`CASE_loads.csv`, sums in `CASE_loads_summary.csv`). `test/edge_divertor_loads.nml` is an example.

| Cause | Births | Energy | Motion |
|---|---|---|---|
| neutrons | D-T reactions \(n_Dn_T\langle\sigma v\rangle\) | 14.08 MeV | straight line |
| radiation | \(n^2T^{1/2}\), and a given share uniform in a layer at the edge | given power | straight line |
| alpha particles | D-T reactions | 3.52 MeV | (1), for the time `alpha_time_s` |
| ions | layer outside of the boundary, \(e^{-d/\lambda_n}\) | Maxwellian | (1), sheath drop at the wall |
| light impurity | with the ions, a given share of them | Maxwellian | (1) with thermal force, sheath drop |
| electrons | with the ions | \(2T_e\) per charge | as the ions |

Ions, impurity and electrons together are scaled to the given power. Density and temperature of the plasma follow from their profiles over the label

\[ x=1-\frac{\langle d\rangle}{\max\langle d\rangle}, \tag{3} \]

with the distance \(d\) to the boundary of the closed region, averaged along the field line. It is constant on surfaces and in ergodic regions and needs neither nested
surfaces nor a flux function. The background is a spline of \(\ln n\) and \(\ln T\).

## Erosion

`mc_wall_source` launches the atoms that a run has sputtered, with Thompson energies and cosine directions. They are ionised, turn about the field, meet the plasma by (1),
diffuse and return, sputter or pass the boundary of the closed region. The last share is the source of the [impurities in the plasma](impurity-transport.md).

With `erosion_markers` in `&loads` and the ADF11 files of the wall material, `edge_divertor` follows the atoms that ions, alpha particles and the light impurity sputter and writes
gross and net erosion and the loss in mm per year of plasma for each strip (`CASE_erosion.csv`), and the atoms per second that cross the boundary and reach `delta_core_m`
behind it (`CASE_erosion_summary.csv`).

**Neutrons.** A neutron of 14.08 MeV gives a tungsten atom at most \(\varepsilon=4A\,E_n/(A+1)^2=303\) keV. With at most 5 barn per atom, all energy left within
\(\Delta=1\) nm of the surface and \(U_s=8.68\) eV per released atom,

\[ Y_n<\frac{N\sigma\Delta\,\varepsilon}{U_s}=1.1\times10^{-3}. \tag{5} \]

A load of 1 MW/m² removes less than \(5\times10^{14}\) atoms/(m² s) or 0.3 µm per year. Plasma ions at a target remove \(10^{20}\) to \(10^{22}\) atoms/(m² s).

| Check | Reference | Result |
|---|---|---|
| return on the first gyration, wall along \(\mathbf B\), launch along the normal, ionisation rate \(\nu\) | \(1-e^{-\nu/\omega_c}\) | within 1.3 standard errors for \(\nu/\omega_c\) of 0.3, 1 and 3 |
| energy of an ion after (4) at 5 and 1.5 degrees | \(V\,T_e\) | within 0.5 % |

Tungsten samples in DIII-D, 2.25 T at 1.5 degrees to the wall, \(D_\perp=1\) m²/s, sputtered by C³⁺ (`wall_erosion_samples`, runs with the user's ADF11 files of tungsten).
Share of the sputtered atoms that returns to the sample:

| Density, temperature | Diameter | MILCA | Other code | Measured |
|---|---|---|---|---|
| \(1.5\times10^{19}\) m⁻³, 31 eV [3] | 1 cm | 60 % | 63 to 67 % | 63 %, corrected 67 % |
| | 1 mm | 8 % | 9 to 14 % | |
| \(4.5\times10^{19}\) m⁻³, 20 eV [4] | 1 cm | 75 % | 74 % | 71 %, corrected |
| | 1 mm | 16 % | 19 % | |

Without the field (4) the first sample gets back 50 %. The statistical error is below 0.4 %. The density of the first experiment is that of the sheath calculation in [3], and a
density of \(2.5\times10^{19}\) m⁻³ gives 68 %. The returning ions of the second case have 50 eV and 46 degrees to the normal, against 97 eV and 17 degrees in [4]. A Debye part of
20 % of the drop makes it 35 eV and 63 degrees, so the Debye part that [4] keeps does not explain the difference. Self-sputtering is therefore less certain than the return.

## Hydrogen atoms

An ion on the wall comes back as an atom: reflected with probability and energy \(R_N\), \(E R_E/R_N\) ([reflection](edge-impurities.md#walls)), else with 3 eV, together with the
probability \(R\) (`recycling`). The atom flies straight until

| Event | Rate | Atom | Plasma receives |
|---|---|---|---|
| ionisation | \(n_e S(T_e,n_e)\) | ends | one ion, \(m\mathbf v\cdot\mathbf b\), \(\tfrac12mv^2\) |
| charge exchange | \(n_i k_{cx}(T,n)\) | velocity \(\mathbf v'\) of an ion, Maxwellian with flow. \(k_{cx}(T,E)\) with \(E\) in the frame of the ions if the data have an energy | \(m(\mathbf v-\mathbf v')\cdot\mathbf b\), \(\tfrac12m(v^2-v'^2)\) |
| wall | | reflected, released or pumped | |

`CASE_neutrals.csv` holds density, ion source, parallel force and ion heating of each cell for a fluid model ([transport in 3D](transport-3d.md)). Rates are the user's ADF11 files
(scd, ccd) of hydrogen.

### Molecules

With `molecules` of `mc_particle_t` the atoms and ions that the wall does not reflect leave it in pairs as molecules, at the temperature of the wall with a cosine
distribution. A molecule flies straight until

| Event | AMJUEL [8] | Products, energy of each fragment | Electrons pay |
|---|---|---|---|
| ionisation | H.4 2.2.9 | D₂⁺ | 15.4 eV |
| dissociation | H.4 2.2.5g | 2 D, 3 eV | 10.5 eV |
| dissociative ionisation | H.4 2.2.10 | D + D⁺, 5 eV | 25 eV |
| charge exchange with D⁺ | H.2 3.2.3 at \(T_im_H/m_D\) | D₂⁺ and an atom with the velocity of the ion | |
| elastic collision with D⁺ | H.3 0.3D at \(T_im_H/m_D\) and the energy of an H₂ as fast as the molecule | molecule, isotropic in the centre of mass | |
| wall | | molecule of the wall or pumped | |
| D₂⁺, dissociation | H.4 2.2.12 | D + D⁺, 4.3 eV | 10.4 eV |
| D₂⁺, ionisation | H.4 2.2.11 | 2 D⁺, 0.25 eV | 15.5 eV |
| D₂⁺, recombination | H.4 2.2.14 | 2 D, \(0.448\,T_e\) | \(0.896\,T_e\) |

The fragments fly apart from the velocity of the molecule in opposite directions. Reactions and energies are those of the published kinetic case of SOLPS-ITER [9]. D₂⁺ breaks where
it is made, in the shares of its three rates, since it lives for a few mm of its way at \(10^{18}\) m⁻³. One number is a molecule, two nuclei. The tallies per cell are molecules, their
energy, ions made less ions used, and the power from the electrons. The rates come from a file of the user in the layout of AMJUEL, MILCA contains none.

## Charge states

An ion of charge \(z\) changes to \(z\pm1\) with

\[ \nu_{z\to z+1}=n_eS_z(T_e,n_e),\qquad \nu_{z\to z-1}=n_e\alpha_z(T_e,n_e)+n_H\,k_z(T,n_e), \tag{7} \]

ionisation, recombination and capture of the electron of a hydrogen atom. \(n_H\) is the density of atoms of the previous section, \(k_z\) the ADF11 file (ccd) `exchange_file`.
The number in each charge state and cell is a tally. Outside of the tables the rates are zero, and the output gives the number of particles there.

## Checks

`edge_divertor_loads_app`: neutrons bring 400 of 500 MW, radiation and thermal particles their given power to the closed wall, within \(10^{-4}\). Every sputtered atom ends once, and the net loss of the wall equals the atoms that do not come back.

`wall_erosion_fluid`: fluid particles from a uniform source between plates at the distance \(H\), inclined by \(\alpha\) to the field, live
\(H^2/12(D_\parallel\sin^2\alpha+D_\perp\cos^2\alpha)\) within \(1.1\pm1\) %, extrapolated to steps of no length.

`wall_erosion_exchange`, hydrogen atoms in a uniform plasma:

| Check | Reference | Result |
|---|---|---|
| mean square of the way with charge exchange alone at the rate \(\nu\) | \(2T/(m\nu^2)\,(\nu t-1+e^{-\nu t})\) | ratio 0.9995 |
| mean life | \(1/(n_eS)\) | \(1.003\pm0.003\) |
| momentum and energy received by the plasma after any number of exchanges | those of the launch | \(10^{-9}\) |

`plasma_mc_molecules`, molecules and their atoms in a uniform plasma with constant rates:

| Check | Reference | Result |
|---|---|---|
| density of molecules with the temperature of the wall, \(v_T=(2T/m)^{1/2}\) | \(\propto\int_0^\infty e^{-u^2-\nu x/(uv_T)}du\) | within 1.7 % |
| nuclei and ions | those of the launch | \(3\times10^{-13}\) |
| energy of wall, plasma, electrons and fragments | sum is zero | \(4\times10^{-15}\) |
| ions per molecule | shares of the rates, 0.0750 | 0.0758 |
| energy from the electrons and to the fragments per molecule | 14.921 and 7.461 eV | 14.929 and 7.462 eV |
| heat of elastic collisions, momentum of charge exchange | means over the Maxwellian | ratio 1.004 and 0.997 |

Molecules of 0.1 eV that enter a slab of \(10^{19}\) m⁻³, \(T_e=T_i=T\), and end at either side, against the kinetic grid code KN1DPy, a port of KN1D [10], with the same rates of the
electrons. Elastic collisions follow the cross sections of Janev there and AMJUEL here:

| \(T\), width | Number of molecules | Mean depth | Atoms made | Ions made |
|---|---|---|---|---|
| 5 eV, 50 mm, MILCA over KN1DPy | 0.93 | 0.99 | 0.93 | 0.93 |
| 10 eV, 20 mm | 0.97 | 1.01 | 0.97 | 0.96 |
| 20 eV, 15 mm | 0.98 | 1.02 | 0.98 | 0.98 |

With 20 to 40 speeds KN1DPy changes by 1 % at 10 eV. Without elastic collisions the number in MILCA is 8 % higher there.

Alpha particles without collisions in the NCSX vacuum field scaled to 1.7 m and 5.7 T, 1000 births at half of the flux, wall at the last closed surface, against the symplectic orbits
of [SIMPLE](https://github.com/itpplasma/SIMPLE) in Boozer coordinates ([script](../benchmarks/alpha-loss/README.md)):

| Time | Lost, SIMPLE | Lost, MILCA guiding centre | Lost in both | Lost, MILCA with gyration at the wall |
|---|---|---|---|---|
| 50 µs | 6.8 % | 6.7 % | 6.5 % | 8.3 % |
| 1 ms | 22.5 % | 22.1 % | 19.7 % | 23.1 % |

The statistical error is 0.8 % and 1.3 %. Prompt losses leave at the same time within 0.2 µs (median) and at the same place within 0.2 m, less than 0.4 % of the length of their path.

The same 3.5 MeV births at half of the flux in the same VMEC files, scaled to 1.7 m and 5.9 T, without collisions, in Boozer angles. Each cell holds the number of 2048 lost within 10 ms in the
code / in MILCA and, in brackets, the births that only the code / only MILCA loses ([runs and scripts](https://github.com/itpplasma/simple-benchmark)):

| Code | Orbit | QH, \(\beta=0.05\) | W7-X | NCSX | LHD |
|---|---|---|---|---|---|
| SIMPLE, Boozer angles | no \(K\) | 4 / 4 (0 / 0) | 536 / 526 (35 / 25) | 578 / 583 (8 / 13) | 335 / 332 (129 / 126) |
| FIRM3D, tolerance \(10^{-8}\) | no \(K\) | 4 / 4 (0 / 0) | 537 / 526 (35 / 24) | 568 / 583 (15 / 30) | 329 / 332 (121 / 124) |
| ESSOS, 1024 births | no \(K\) | | 245 / 248 (18 / 21) | | |
| SIMPLE, flux coordinates | \(K\) | 4 / 4 (0 / 0) | 531 / 537 (36 / 42) | 581 / 587 (6 / 12) | 327 / 317 (131 / 121) |
| ASCOT5, 1024 births | \(K\) | | 252 / 255 (18 / 21) | | 182 / 166 (80 / 64) |
| MILCA, tolerance \(10^{-9}\) for \(10^{-8}\) | \(K\) | 4 / 4 (0 / 0) | 530 / 537 (25 / 32) | 585 / 587 (4 / 6) | 314 / 317 (101 / 104) |

Most of the differences are chaotic orbits: of 2048 births, a smaller tolerance alone changes the fate of 57 in W7-X, 10 in NCSX and 205 in LHD, another code that of 59 to 78, 18 to 45 and 245 to
255. Of the births whose fate at 10 ms is the same in 16 runs with the angles shifted by \(10^{-6}\) rad (1902, 1972 and 1470), SIMPLE and FIRM3D give another one to 3 to 10, but FIRM3D in NCSX to 30.

This difference is the field. The file has a radial current, which changes \(G\) and \(I\) on a surface by 4 %, and the \(B\) of booz_xform in it is not that of geometry and \(\lambda\) in MILCA and SIMPLE.
FIRM3D and MILCA give 52 births another fate within 0.1 ms and 45 within 10 ms, and 0 and 22 with the \(B\) of booz_xform in MILCA.

The same births followed for 1 s, in more equilibria. Each cell holds the number lost in the code / in MILCA and, in brackets, the births that only the code / only MILCA loses
([0.1 and 1 s, sources](../benchmarks/alpha-loss/README.md)). QI is quasi-isodynamic. Of 2048 births unless noted, an empty cell was not run:

| Equilibrium | SIMPLE, Boozer angles, no \(K\) | SIMPLE, flux coordinates, \(K\) | ASCOT5, \(K\), 1024 births | ESSOS, no \(K\), 1024 births | FIRM3D, \(10^{-10}\), no \(K\), 1024 births | FIRM3D, \(10^{-8}\), no \(K\) |
|---|---|---|---|---|---|---|
| ATEN | 0 / 0 (0 / 0) | 0 / 0 (0 / 0) |  |  |  | 0 / 0 (0 / 0) |
| QH, \(\beta=0.05\) | 4 / 4 (0 / 0) | 4 / 4 (0 / 0) |  |  |  | 4 / 4 (0 / 0) |
| W7-X | 682 / 692 (2 / 12) | 689 / 691 (5 / 7) | 327 / 329 (3 / 5) | 324 / 330 (1 / 7) | 328 / 330 (3 / 5) | 610 / 692 (6 / 88) |
| W7-X, \(\beta=0.005\) | 775 / 771 (25 / 21) | 772 / 771 (24 / 23) |  |  |  |  |
| NCSX | 593 / 594 (0 / 1) | 595 / 594 (2 / 1) |  |  |  | 622 / 594 (30 / 2) |
| LHD | 655 / 657 (2 / 4) | 659 / 657 (6 / 4) | 345 / 349 (0 / 4) |  |  | 744 / 657 (100 / 13) |
| HSX | 408 / 415 (14 / 21) | 425 / 418 (13 / 6) | 235 / 214 (25 / 4) | 211 / 213 (9 / 11) |  | 566 / 415 (171 / 20) |
| N3ARE | 550 / 551 (0 / 1) | 551 / 551 (0 / 0) |  |  |  | 573 / 551 (23 / 1) |
| CTH-like | 752 / 749 (3 / 0) | 753 / 749 (4 / 0) | 368 / 366 (2 / 0) | 367 / 366 (1 / 0) | 371 / 366 (5 / 0) | 923 / 749 (174 / 0) |
| CSX |  | 826 / 826 (0 / 0) | 418 / 411 (7 / 0) |  |  |  |
| QA, vacuum | 189 / 188 (4 / 3) | 184 / 184 (3 / 3) | 77 / 82 (2 / 7) |  |  | 189 / 188 (16 / 15) |
| QA, \(\beta=0.025\) | 149 / 145 (22 / 18) | 134 / 148 (13 / 27) |  |  |  | 128 / 145 (11 / 28) |
| ITER, tokamak | 50 / 50 (0 / 0) | 50 / 50 (0 / 0) |  |  |  |  |
| QI, 2 periods, \(\beta=0.005\) | 299 / 300 (0 / 1) | 267 / 300 (5 / 38) | 138 / 159 (3 / 24) |  |  | 338 / 300 (40 / 2) |
| QI, 3 periods, \(\beta=0.025\) | 184 / 183 (3 / 2) | 176 / 182 (2 / 8) |  |  |  |  |
| QI, 1 period, \(\beta=0.01\) | 946 / 955 (41 / 50) | 945 / 962 (44 / 61) |  | 396 / 478 (12 / 94) |  | 865 / 955 (46 / 136) |

- SIMPLE in Boozer angles and MILCA differ by at most 10 of 2048 births, 0.5 %, in the number lost.
- SIMPLE in flux coordinates and MILCA differ by at most 17, 0.8 %, but by 33 in the QI with 2 periods. ASCOT5, in space, loses fewer there as well. SIMPLE with \(K\) in Boozer angles loses 299 and MILCA 300: the cause
  is the angles, not the orbits. The file has a radial current, with which Boozer angles are not exact. Without it MILCA loses 209.
- ASCOT5 in HSX loses 21 of 1024 more than MILCA, 3.9 standard deviations. The cause is the field of ASCOT5 on its cylindrical grid. Its interpolation between the surfaces leaves \(|\mathbf B\cdot\nabla s|/(B|\nabla s|)=2\times10^{-4}\) (rms), and
  a grid twice as fine does not lower it. From smooth harmonics it is \(4\times10^{-5}\). Over 1 s at the tolerance \(10^{-8}\) ASCOT5 loses 242 in the interpolated field and 219 in the smooth one, 28 births only in the first and 5 only in the second.
  MILCA loses 214 and at a tenth of the tolerance 212. The 5 more in the smooth field are 1.3 standard deviations. Late losses make the difference: up to 30 ms the three have 189, 176 and 179.
  Neither angles nor tolerance explain it, as SIMPLE at small steps loses 213 to 218. 396 births are enough for this, those with \(w B_{\max}>0.95\,E\), as the other 628 pass all maxima of \(B\) and no run loses them. 252 of them, which no code loses
  between 20 ms and 1 s, were followed for 30 ms only.
  Orbits of MILCA in space lose 2.6 times as many in HSX within 10 ms as in Boozer angles, and the number falls with a finer grid.
- FIRM3D at the tolerance \(10^{-8}\) is not converged at 1 s: of the same 1024 births it loses 296 instead of 328 at \(10^{-10}\) in W7-X and 452 instead of 371 in the CTH-like field.
- ESSOS loses 82 of 1024 fewer in the QI with 1 period. Its \(B\) is that of booz_xform, as in FIRM3D, and the file has a radial current. Whether this explains all of it is open.
- At the tolerance \(10^{-9}\) for \(10^{-8}\) the number in MILCA changes by 2 to 5 of 2048 in W7-X, LHD, HSX and the QA with \(\beta=0.025\), and the energy by at most \(1\times10^{-4}\) for \(9\times10^{-4}\) (rms).

One run to 1 s takes 0.3 to 1.5 hours with 32 threads for 2048 births.

Alpha particles followed with collisions, published against calculated share of their energy that reaches the wall:

| Case | Followed for | MILCA | SIMPLE | Published | Difference of the inputs |
|---|---|---|---|---|---|
| ITER, \(q_{95}=5.3\) | 20 ms | 0.66 % | | 0.14 % [5] | analytic equilibrium and assumed profiles here, scenario at 9 MA with field ripple and a wall in 3D in [5] |
| ITER, \(q_{95}=3\) | 20 ms | 0.19 % | | | as above |
| ARIES-CS, profiles and births of [6] | until slowed down | \(5.07\pm0.07\) % | \(5.06\pm0.13\) % | 5 % [6] | public boundary of ARIES-CS, not known to be that of [6] |
| the same, \(\beta=6.4\) % | until slowed down | | \(5.5\pm0.2\) % | | |

ITER confirms nothing, because the equilibrium and profiles of [5] are not published as files.

**ARIES-CS.** The equilibrium has the boundary, pressure (\(\beta=4.06\) %) and net current (3.45 MA) of the public design input. [6] calls this \(\beta\) its reference case and gives 6.4 %
for the design point, without saying to which of them the 5 % belong. The current direction follows from the rotational transform:

| | Axis | Largest | Edge |
|---|---|---|---|
| design current | \(0.407\pm0.001\) | 0.678 | \(0.665\pm0.001\) |
| no current | 0.47 | 0.50 | 0.50 |
| current reversed | 0.50 | 0.50 | 0.29 |
| Fig. 12 of [6] | 0.41 | 0.68 | 0.665 |

The loss depends on the place of the births (SIMPLE without \(K\), 16000 particles, energy):

| Density and temperature | Births by fusion rate | Births \((1-r/a)^8\) as in [6] |
|---|---|---|
| flat density, temperature from the pressure | \(17.3\pm0.3\) % | \(9.2\pm0.4\) % |
| both \(\propto1-(r/a)^2\) as in [6] | \(8.7\pm0.2\) % | \(5.1\pm0.2\) % |

[6] reports similar losses for a hollow density. The flat density does not confirm this.

MILCA follows its particles in the confined region, SIMPLE here in canonical flux coordinates, which also keep \(K\), both with 16000 particles until they are slowed down:

| Energy lost after | MILCA | SIMPLE |
|---|---|---|
| 1 ms | \(0.10\pm0.02\) % | \(0.10\pm0.02\) % |
| 10 ms | \(3.24\pm0.12\) % | \(2.88\pm0.14\) % |
| slowed down | \(5.44\pm0.14\) % | \(4.93\pm0.17\) % |

- They differ by 2.3 standard errors, so that 10 % between the codes is not excluded.
- Without \(K\), in Boozer angles, SIMPLE gives \(5.1\pm0.2\) % here, and in the same equilibrium without the \(m=6\) terms of the boundary 5.1 % without and 5.2 % with it.
- Orbits in space give \(6.2\pm0.2\) % in the latter, also with half the spacing of the field grid or a quarter of the step up to 10 ms. The cause is open
  ([X1](prediction-roadmap.md#next-steps-and-open-fixes)).

`ctest -R boozer_mc`, alpha particles of 20 keV in the ellipse with 3 % beta on the axis:

| Check | Reference | Result |
|---|---|---|
| drift in \(r\), \(\theta\), \(\zeta\) at 60 points | guiding centre in space, (8), (9) of [edge divertor](edge-divertor.md#monte-carlo) | within 0.3 %, 5 % without \(K\) |
| energy without collisions | constant | \(2\times10^{-4}\), \(2\times10^{-6}\) at the errors per step \(10^{-5}\), \(10^{-7}\) |
| births at a uniform rate within \(r=1/2\) | volume 0.260 | 0.261 |
| energy after 1 ms in a uniform plasma | 0.242 from drag and diffusion | \(0.255\pm0.009\) |
| lost or not at \(s=0.9\), 400 births of 200 keV, \(B\) without dependence on \(\zeta\) | \(\cos\theta\) on the orbit from energy and \(uG-\chi\) | all 400 agree, 234 lost |
| \(\cos\theta\) at the loss | the same | \(5\times10^{-6}\) |
| \(\Gamma_c\) in many short wells of equal depth, `ctest -R wells_ripple` | \(\gamma_c\) from the slopes of the mean of \(B\), (12) in closed form | \(8\times10^{-4}\) |

`ctest -R plasma_mc`, alpha particles of 3.52 MeV in a single-null tokamak of 2 m and 5 T:

| Check | Reference | Result |
|---|---|---|
| lost or not, 300 births | level line of the energy in \((R,Z)\) at given \(\mu\) and \(P_\varphi\), without time or drifts | all 300 agree, 63 lost |
| place of the impact | end of this line | within 0.4 mm |
| energy, \(P_\varphi\) as guiding centre | constant | \(1\times10^{-5}\), \(8\times10^{-5}\) |
| energy, \(P_\varphi\) as particle | constant | \(1\times10^{-9}\), \(3\times10^{-4}\) |
| \(P_\varphi\) of particle against guiding centre, field times 3 | falls by 9 | 8.96 |
| Coulomb logarithm (10) for alpha particles and tungsten on D, T and electrons, four plasmas | SIMPLE 2.1.1 | \(5\times10^{-7}\) |
| flux of a Maxwellian in \(u\) with (10) | zero | \(1.4\times10^{-6}\) of the added drift |
| speed after \(0.4\,\tau_s\) | \(v^3=(v_0^3+v_c^3)e^{-3t/\tau_s}-v_c^3\) with finite \(v/v_e\) | 0.3 % |
| energy of tungsten in deuterium | \(\tfrac32T\) | \(1.503\pm0.031\) |
| share left after \(Dt=0.05,\,0.12,\,0.25\,a^2\) in a sphere of radius \(a\), diffusion (6) across a toroidal field, births at \(e=a/2\) | \(2\sum_k(-1)^{k+1}\frac{\sin(k\pi e/a)}{k\pi e/a}e^{-(k\pi/a)^2Dt}\) | 0.782, 0.411, 0.121 for 0.783, 0.408, 0.122, errors 0.002 |
| time in the charge states 0 to 4 in a uniform plasma with atoms, (7) | rate equations | within \(1.3\times10^{-3}\) of the whole |
| the same, late | \(N_z\nu_{z\to z+1}=N_{z+1}\nu_{z+1\to z}\) | within \(6\times10^{-4}\) |
| density of atoms of one speed \(v\) in front of a wall, ionisation at the rate \(\nu\), flux \(\Gamma\) | \(\frac{2\Gamma}vE_2(x\nu/v)\), \(x<2v/\nu\) | within 0.6 % |
| uniform density of fluid particles along the field after 12 m | stays: outward shift 0 | \(0.7\pm0.7\) mm, 10 mm without \(D_\parallel\nabla\cdot\mathbf b\) |
| sum of all ends | births | \(10^{-12}\) |
| straight lines from a point off the centre of a sphere | solid angle of each strip | \(\chi^2\) per strip 0.77 |
| label (3) on five surfaces of the flux function | one value on each | spread below 0.003 |

### Fluid particles through an island

Births \(e^{-r^2/(0.3\,\mathrm m)^2}\) in a torus of \(R=3\) m with an absorbing wall at \(r=1\) m, \(q=1.5+r^2\), a 2/1 island of 0.44 m width at \(r=0.7\) m, \(D_\perp=1\) m²/s,
\(D_\parallel=10^5\) m²/s. Reference is the steady state of the [mesh solver](transport-3d.md), where the island lowers the number of particles by 14.5 % (`heat_3d_walk` with fewer particles):

| \((2D_\parallel h)^{1/2}\) | Number in the torus, particles over mesh | Change of the density by the island, projected on that of the mesh |
|---|---|---|
| 3 m | \(1.013\pm0.003\) | \(0.95\pm0.02\) |
| 2 m | \(1.006\pm0.002\) | \(0.99\pm0.01\) |
| 1 m | \(1.003\pm0.003\) | \(1.00\pm0.02\) |

The error of the step is that of the wall, which steps of the width \(s\) see \(0.58\,s\) farther out. The step across the field in the first line is 9 mm.

### Orbits as a fluid around an X point

Two smoothed currents in a torus of \(R=3\) m, 0.76 m from the axis to the X point, walls 0.24 m below it and 1 m to the sides. The poloidal field is 7 % of the
toroidal one. Births \(e^{-d^2/(0.1\,\mathrm m)^2}\) at the outer end of the closed surfaces, \(D_\perp=1\) m²/s. Fluid particles have the given \(D_\parallel\). Orbits are deuterons
of 100 eV that collide by (1) with deuterons, mean free path \(\lambda=v_t/\hat\nu\), \(D_\parallel=1.119\,\lambda v_t\) from the
[drift kinetics between walls](edge-wall-loads.md), in a field so strong that they do not drift. Reference is the mesh solver with density zero on the wall for the fluid. The density of
orbits falls to zero only at \(3.06\,\lambda\) behind the wall along the field, as follows from the same drift kinetics, and the wall of the mesh lies there.

| Number of particles over mesh | Share | Fluid, \(D_\parallel=1.1\times10^5\) m²/s | Orbits, \(\lambda=1\) m | Orbits, 0.5 m | Orbits, 0.25 m |
|---|---|---|---|---|---|
| all | 1 | \(0.995\pm0.012\) | \(1.008\pm0.011\) | \(0.992\pm0.009\) | \(0.988\pm0.008\) |
| on closed surfaces | 0.63 to 0.79 | \(0.993\pm0.014\) | \(1.020\pm0.014\) | \(0.989\pm0.011\) | \(0.978\pm0.013\) |
| outside, above the X point | 0.19 to 0.34 | \(1.001\pm0.006\) | \(0.991\pm0.006\) | \(1.006\pm0.007\) | \(1.011\pm0.007\) |
| below the X point, inner | 0.01 | \(1.039\pm0.014\) | \(0.83\pm0.01\) | \(0.96\pm0.02\) | \(0.97\pm0.02\) |
| below the X point, outer | 0.01 to 0.02 | \(1.032\pm0.010\) | \(0.83\pm0.01\) | \(0.94\pm0.01\) | \(0.96\pm0.01\) |

- With density zero on the wall the mesh has 10 % (\(\lambda=1\) m), 6 % (0.5 m) and 5 % (0.25 m) too few particles, and a third too few in the legs at 1 m.
- In the legs, 1 % of the particles, orbits lack 17, 5 and 4 %, and the fluid has 3 to 4 % too many. There the density changes over the length of the jump.

Tests with fewer particles are `edge_orbit_diffusion_fluid` and `_orbits`.

### Radial diffusion by collisions

Deuterons of 100 eV on heavy ions, so that (1) scatters the pitch alone with the frequency \(\nu\), start on the surface at half of the flux of the same tokamak, \(q=2.9\). After the pitch
is forgotten the variance of the flux grows as \(2Dt\). Reference is the drift kinetic equation on this surface at one energy
([monoenergetic coefficients](drift-kinetics.md)), with no input in common but the field (`plasma_mc_banana`, `_plateau`, `_collisional` with fewer particles):

| \(\nu qR/v\) | Range | Classical share, (8) | \(D\) of the orbits over drift kinetics |
|---|---|---|---|
| 0.02 | banana | 3 % | \(0.999\pm0.008\) |
| 0.2 | plateau | 8 % | \(0.999\pm0.008\) |
| 2 | collisional | 13 % | \(1.006\pm0.007\) |

The same in the scaled NCSX field at \(s=0.35\) of the toroidal flux, \(\iota=0.418\), \(R=7.6\) m ([script](../benchmarks/radial-diffusion/README.md)):

| \(\nu\) over the speed [1/m] | \(\nu qR/v\) | Classical share | \(D\) of the orbits over drift kinetics |
|---|---|---|---|
| 0.1 | 1.8 | 30 % | \(0.992\pm0.022\) |
| 0.03 | 0.55 | 27 % | \(1.017\pm0.015\) |
| 0.01 | 0.18 | 17 % | \(0.976\pm0.016\) |
| 0.003 | 0.055 | 7 % | \(1.012\pm0.016\) |
| 0.001 | 0.018 | 3 % | \(0.990\pm0.012\) |
| 0.001, electric drift \(\omega_E/v=0.001\) 1/m | 0.018 | 3 % | \(1.022\pm0.014\) |
| 0.0003 | 0.005 | 1 % | \(1.037\pm0.018\) |
| 0.0003, electric drift \(\omega_E/v=0.001\) 1/m | 0.005 | 1 % | \(1.005\pm0.024\) |

At \(s=0.5\), \(\iota=0.4285\) next to 3/7, the orbits give \(0.081\pm0.001\) of drift kinetics at \(\nu/v=0.01\) 1/m. The kinetic equation stays on one surface, where a harmonic
of \(B\) is resonant. The orbits, which move by 0.03 in \(s\) (rms), leave the resonance. Coefficients of one surface do not hold there.

Fully ionised carbon, a trace in deuterium of \(10^{20}\) m\(^{-3}\) at the same temperature \(T\), with all terms of (1) and (8), against the diffusion coefficient of
[impurity transport](impurity-transport.md) with the full linearised operator (`plasma_mc_carbon`, `_hot_carbon` with fewer particles):

| \(T\) | \(\nu qR/v\) | \(D\) of the orbits over drift kinetics |
|---|---|---|
| 1 keV | 0.64 | \(1.005\pm0.007\) |
| 4 keV | 0.04 | \(1.004\pm0.012\) |

The kinetic equation leaves out the friction on electrons, \((m_e/m_D)^{1/2}=1.6\) % of that on deuterium. It is added to the reference and makes 1.1 and 1.3 % there.
With collision steps 2.5 times longer the ratios are \(1.015\pm0.009\) and \(1.019\pm0.010\).

## Limits of the model

- Test particles: they do not change the plasma or the field.
- The change from guiding centre to particle is of second order in the Larmor radius, 0.7 % of the flux between axis and edge here.
- Radiation and neutrons end at the first surface: no reflection, scattering or volume heating.
- The share of the ions that crosses the boundary at each place is not calculated. It comes with the transport of the edge.
- A jump of \(n\) or \(T\) between profile and edge spreads over one cell of the grid.
- Molecules have no levels of vibration of their own, and D₂⁺ does not move. Collisions between neutrals and negative ions are left out. The energies of the fragments are means, and
  what the electrons pay beyond them and the ions is light and binding energy. The ions of `edge_divertor` come back as atoms.
- The plasma is given. Tungsten that radiates, dilutes or cools the edge does not act back on it.
- One mean energy of the impacts per triangle sets the largest energy of the sputtered atoms.
- Yields and reflection at normal incidence.
- The sheath (4) changes at the edge between two triangles, where the energy of a particle jumps.
- No finite Larmor radius in the drift between birth and wall.

## Sources

1. P. Helander and D. J. Sigmar, Collisional Transport in Magnetized Plasmas (Cambridge, 2002), Chs. 3 and 6.
2. Y. Homma and A. Hatayama, J. Comput. Phys. 231, 3211 (2012), [doi](https://doi.org/10.1016/j.jcp.2011.12.037).
3. R. Ding et al., Simulation of gross and net erosion of high-Z materials in the DIII-D divertor, [OSTI 1238648](https://www.osti.gov/servlets/purl/1238648).
4. J. N. Brooks et al., Analysis of a tungsten sputtering experiment in DIII-D, [OSTI 1184989](https://www.osti.gov/servlets/purl/1184989).
5. T. Koskela et al., 36th EPS Conference on Plasma Physics, P-4.160 (2009), [PDF](https://pure.mpg.de/rest/items/item_2141772/component/file_3374599/content).
6. L. P. Ku et al., Physics design for ARIES-CS, [PPPL-4265](https://bp-pub.pppl.gov/pub_report/2008/PPPL-4265.pdf) (2008).
7. J. L. Velasco et al., Nucl. Fusion 61, 116059 (2021), (14) and (16), [doi](https://doi.org/10.1088/1741-4326/ac2994).
8. D. Reiter, The data file AMJUEL: additional atomic and molecular data for EIRENE, [PDF](https://www.eirene.de/Documentation/amjuel.pdf).
9. Kinetic case of SOLPS-ITER for TCV-X21, [arXiv:2609.27435](https://arxiv.org/abs/2609.27435).
10. B. LaBombard, KN1D: a 1-D space, 2-D velocity, kinetic transport algorithm for atomic and molecular hydrogen in an ionizing plasma, PSFC-RR-01-3 (MIT, 2001). [KN1DPy](https://github.com/W-M-plasma-group/KN1DPy).
