# Fast ions

What do fast ions of beams, waves and fusion reactions give to the thermal plasma, and where does the rest of their power go?

## Profiles for the transport

The type `fast_ion_profiles_t` (`src/mhd/fast_ions.f90`) is the only form in which fast ions reach the transport. Shells lie between edges of \(\rho\), the root of the
normalised toroidal flux, and hold averages over their volume \(\Delta V\), so that \(dV/d\rho=\Delta V/\Delta\rho\). SI units.

| Entry | Definition |
|---|---|
| `electrons`, `ions` | \(p_e,\,p_i\): energy that electrons and ions receive by collisions, W/m³ |
| `thermal` | \(p_{th}\): energy of the fast ions when they join the thermal plasma, W/m³ |
| `particles`, `density` | ions that join the thermal plasma, 1/(m³ s), and density of the fast ions \(n_f\), 1/m³ |
| `parallel`, `perpendicular` | \(p_\parallel=\langle\int mv_\parallel^2f\,d^3v\rangle\), \(p_\perp=\langle\int\tfrac12mv_\perp^2f\,d^3v\rangle\), Pa |
| `unshielded`, `current` | \(\langle\mathbf j\cdot\mathbf B\rangle/\langle B^2\rangle^{1/2}\) of the fast ions alone and with the electrons that they drag, positive along \(\mathbf B\), A/m² |
| `charges`, `mass`, `charge` | \(\sum_fZ_fn_f\), 1/m³, and mass and charge number of the ions, means over their density. The table has the last two in a line above its columns |
| `reactions` | reactions with thermal ions per channel, 1/(m³ s): D(t,n), D(d,n), D(d,p), ³He(d,p), in the table `D_T_n`, `D_D_n`, `D_D_p`, `He3_D_p` |
| `power`, `source` | power and particles per second of the source |
| `lost`, `escaped` | power and particles per second of each loss |
| `stored`, `growth` | \(dW_f/dt\), \(dN_f/dt\) of the fast ions, 0 in a steady state |

| Loss | Meaning |
|---|---|
| `shine` | atoms of the beam that cross the plasma |
| `beside` | atoms of the beam that pass beside the plasma |
| `prompt` | ions that leave before they have completed their first orbit |
| `orbit` | ions that leave later, by collisions, ripple or chaotic orbits |
| `exchange` | ions that leave as atoms after charge exchange |

Every provider closes both balances to rounding, \(k\) over the losses:

\[ P=\sum_{\text{shells}}(p_e+p_i+p_{th})\,\Delta V+\sum_kP_k+\frac{dW_f}{dt},\qquad
S=\sum_{\text{shells}}s\,\Delta V+\sum_kS_k+\frac{dN_f}{dt}. \tag{1} \]

`energy_defect` and `particle_defect` return the difference of both sides. `fast_ion_add` adds sources on the same shells, and `fast_ion_write` writes a table, `fast_ion_read` reads it, and [`nested_equilibrium`](steady-plasma.md#beams) heats its plasma with it.
The energy of the ions that react stays in the plasma, and their number is not subtracted: the error is the share `reactions` / `source`.

| Provider | Model | Zero |
|---|---|---|
| `beam_profiles` of [`neutral_beam`](neutral-beams.md), key `profiles_file` | steady slowing down on the surface of birth | `prompt`, `orbit`, `exchange`, `stored`, `growth`, and `reactions` in a mixture of isotopes |
| `fast_orbit_profiles` of `alpha_orbits`, key `profiles_file` | [orbits](#orbits) from birth until the ion is lost or thermal | none |
| `tail_profiles` of `ion_cyclotron`, key `profiles_file` | [ions heated by waves](ion-cyclotron-tail.md#together-with-the-wave), pressures above the Maxwellian at the input temperature | `density`, `thermal`, `particles`, currents, losses, `reactions`, `stored`, `growth` |

The slowing down without diffusion in energy gives all energy to the plasma. `beam_profiles` moves \(\tfrac32T\) per ion from the thermal ions to
\(p_{th}\), which gives the split of the exact operator ([comparison](neutral-beams.md#comparison-with-the-exact-collision-operator)).

## Orbits

`neutral_beam` writes births with the key `births_file`, `alpha_orbits` follows them with `beam_file` ([input](../examples/fast-orbits/tokamak-orbits.nml)). Every output of the
type above comes from the orbits, in tokamaks and stellarators. The same keys give the profiles of fusion alpha particles without a beam.

| Step | Model |
|---|---|
| births | points at equal distances in the deposited power along the lines of the beam, for each of the three energies. Power and number of every energy are exact |
| centre | \(\mathbf X=\mathbf x+m\mathbf v\times\mathbf B/(ZeB^2)\), then \(s,\theta,\zeta\) in Boozer angles by Newton steps. An ion with its centre outside of the plasma is a prompt loss, or [goes on in space](#to-the-wall) |
| orbit | guiding centre in Boozer angles, [(11) of the wall loads](wall-loads.md#confined-region), lost at the last closed surface |
| collisions | drift and diffusion in energy and pitch on Maxwellian electrons at \(T_e\) and ions at \(T_i\), [as there](wall-loads.md#collisions). Each part is booked for its species |
| plasma | \(n_e\), \(T_e\), \(T_i\) and births at equal distances of \(\rho\) with straight lines between them, for collisions, stopping and reactions as for the beam in `neutral_beam`. Atoms: straight lines of \(\ln n_0\) |
| classical diffusion | with `classical_diffusion`: a random step of the centre in both directions across \(\mathbf B\), of the variance \((m/ZeB)^2\langle\Delta v_\perp^2\rangle/2\) of the collisions, once its length reaches 0.3 % of the minor radius. Speed and pitch stay |
| thermal | an ion at \(E\le\tfrac32T_i\) joins the plasma with its energy, \(p_{th}\) |
| prompt | lost before the centre has gone once around the axis or turned twice |

An entry of a shell is the sum over the markers \(j\) of weight \(w_j\) in ions per second and over the time \(t_{jk}\) that they spend in the shell \(k\):

\[ n_f=\frac1{\Delta V_k}\sum_jw_jt_{jk},\qquad p_\parallel=\frac1{\Delta V_k}\sum_jw_j\int mv_\parallel^2dt,\qquad
\frac{\langle\mathbf j\cdot\mathbf B\rangle}{\langle B^2\rangle^{1/2}}=\frac{Ze}{\Delta V_k\langle B^2\rangle^{1/2}}\sum_jw_j\int v_\parallel B\,dt. \tag{2} \]

The electrons reduce the current by the factor of [(16) of the neutral beams](neutral-beams.md#slowing-down) at the radius of the ion. The markers are split in 16 batches, whose scatter gives the standard error of each entry (`errors_file`).

### To the wall

With `wall_file`, a case of [`edge_divertor`](edge-divertor.md) with its `&geometry`, an ion that crosses the last closed surface goes on as a guiding centre in space in the field of that case, with
equal speed and magnetic moment. It ends on the first triangle that it meets, the last gyration as a [particle](wall-loads.md#motion), with `wall_gyration = .false.` as the centre itself to compare with codes that follow guiding centres only, or comes back into the plasma and goes on in flux coordinates.
An ion that is born with its centre outside of the plasma starts there, and an atom after a charge exchange flies to the wall on its straight line.
An atom that meets the plasma again behind the hole of the torus can be ionised there.
`hits_file` lists triangle, place, energy, time, direction, ions per second and kind of every loss: 1 prompt, 2 later, 3 as an atom. [`wall_heat`](beam-loads.md) makes the load of each triangle from it.

- The fields of both files are compared at the edge. The program stops if they differ by more than `most_field`, 2 %.
- Where the wall is nearer to the plasma than the radius of gyration, an ion meets it with its centre still inside. The distance \(d\) of the wall is tabulated on the surfaces from which it is less than the radius of
  gyration \(\rho_L\) at the largest energy. A step that comes to \(d<\rho_L\) ends there, and the ion goes on in space as above until \(d>\rho_L\) again. This runs on the CPU only, and a card refuses such a wall.
- There are no collisions and no ionisation of atoms outside of the plasma. An ion that meets no wall within 1 ms is lost and counted apart. The profiles hold the ions inside of the plasma only.
- Boozer angles of an edge near an X-point jump with too few harmonics. Such an edge is refused. G-EQDSK files are read up to 0.99 of their flux and need a boundary without X-point.

### Charge exchange

Ions of hydrogen meet atoms at rest of the density \(n_0(\rho)\), key `atoms`, with \(E\) in keV per mass number and the fit (2.3.1) of Janev and Smith [1], \(A=(3.2345,\,235.88,\,0.038371,\,3.8068\cdot10^{-6},\,1.1832\cdot10^{-10},\,2.3713)\):

\[ \nu_{cx}=n_0\sigma_{cx}v,\qquad \sigma_{cx}=\frac{A_1\ln(A_2/E+A_6)}{1+A_3E+A_4E^{7/2}+A_5E^{27/5}}\,10^{-20}\,\mathrm m^2. \tag{3} \]

\(n_0\) is that at the gyrating particle: near the edge it changes by a factor within one radius of gyration. The events have the rate at the largest \(n_0\) that a ring of gyration about the surface can meet, and each of them happens with
the chance of \(n_0\) at the particle over this bound.

The fast atom starts at the gyrating particle with a random phase and flies along a straight line. It is ionised with the stopping cross section of the beam, which makes a new fast ion there, or leaves the plasma. A share can so
be lost after several exchanges. \(n_0\) comes from an edge code and is not calculated here.

### Reactions

\[ R=\sum_jw_j\int n_t\langle\sigma v\rangle_{E_j}dt \tag{4} \]

for fast hydrogen and helium-3 ions in Maxwellian ions \(t\) at rest, with \(\langle\sigma v\rangle\) from [(2) of the fusion of beam ions](beam-fusion.md#equations) and the cross sections of Bosch and Hale [2].

### Time

The markers are counted by their age. With the count \(C(\tau)\) up to the age \(\tau\) and the number alive \(A(\tau)\), a source that steps by \(\Delta S_i\) at \(t_i\) in a plasma at rest gives

\[ Q(t)=\sum_i\Delta S_i\,C(t-t_i),\qquad \frac{dW_f}{dt}=\sum_i\Delta S_i\,A_W(t-t_i), \tag{5} \]

`source_time`, `source_factor` and `profile_times`. One run gives a pulse, a modulated beam and the steady state. The age limits are set such that no count is interpolated.

## Checks

Tests `fast_orbits_*`. The references do not use the orbit program. Rows with an error ± and the three ages of the source hold results with 25600 slowing ions, 80000 ions in thin gas and 160000 flights of atoms. The tests run an eighth, a tenth and a quarter of them.

| Check | Reference | Result | Bound |
|---|---|---|---|
| number, energy, heat to electrons and ions of 60 keV deuterons, electrons at 200 eV, ions at 300 eV, 100 T | backward equation of the energy with its diffusion, frequencies of the NRL formulary | 0.9989 ± 0.0007, 0.9998 ± 0.0005, 1.0002 ± 0.0002, 1.0000 ± 0.0015 | 2·10⁻³ and 4 σ |
| D(d,n) of the same | the same | 1.004 ± 0.001: a step counts the energy before its collision | 10⁻² and 4 σ |
| current of the same with trapped ions | bounce-averaged scattering of the pitch | 1.019 ± 0.002, at an eighth of the density 1.009 ± 0.004: boundary layer at the trapped ions, \(\propto\sqrt\nu\). 1.46 without mirrors | 2·10⁻² and 4 σ |
| density after 0.3, 0.7 and 0.9 of a life, source cut at half | the slowing down in time | 1.001, 0.999, 0.994 | \(T/E\) |
| heat of electrons on orbits through a temperature of 1500 to 100 eV and a density with a kink, \(0.7<\rho<0.8\), to 0.9, to 1 | rate at the place times the energy density from the steps of the orbits | 1.001 ± 0.006, 0.997 ± 0.005, 0.996 ± 0.008. With collisions after every 32nd step and a flat density 0.90 in the first, with a cubic spline through the density 1.12 | 10⁻² and 4 σ |
| a beam at 50 times the field, \(\rho<0.8\): density, heat to electrons and ions | `beam_profiles` | 1.05, 1.02, 0.96 | 7, 5, 7 % |
| wide orbits with losses, births everywhere, pulse | energy and particles | 10⁻¹⁵ | 10⁻¹⁰ |
| ions on the wall after 140 m, births at all radii | the same ions in space from birth to wall, Solov'ev field | same end for 400 of 400, 127 came back into the plasma. 24 hits within 0.2 mm | 2 mm |
| the same | canonical toroidal momentum | 9·10⁻⁶ of the flux, 2·10⁻³ and hits up to 7 cm apart in a chart of half the resolution | 10⁻⁴ |
| ions that stay outside for 5 ms of a slowing-down time of 20 ms | no collisions there | 0.999 of the energy is left after 0.05 ms inside | 0.98 |
| 469 ions born between 0.97 and 1 of the radius with the centre outside | canonical toroidal momentum of the particle at birth | on the wall and back in the plasma within 9·10⁻³ of the flux, second order of the radius of gyration. A centre on the wrong side would be off by about 0.1, twice that radius times the gradient of the flux | 2·10⁻² |
| atoms of fast ions on the wall in a thin plasma | distance of their line from the guiding centre is \(mv_\perp/(ZeB)\), cosine to the field the pitch | 3·10⁻⁹, 2·10⁻¹⁰ | 10⁻⁴, 10⁻⁵ |
| 1000 atoms in a uniform plasma, some of which meet it again behind the hole of the torus | random depth against the way inside the surface of Solov'ev | the same end for all, 14 ionised on the second passage | all |
| power on the wall by prompt losses, later losses and atoms | the account of `alpha_orbits` | rounding of the file | 10⁻³ |
| births in shells | deposition of `neutral_beam` | 0.7 % of the largest | 1 % |
| guiding centre | canonical toroidal momentum of the particle | defect 3.6·10⁻⁴ and 9·10⁻⁵ at twice the field: second order | ratio > 3 |
| ions left in thin gas | \(e^{-\nu_{cx}t}\) | 1.004 ± 0.003, 1.006 ± 0.005, 1.014 ± 0.009 | 4 σ |
| mean square of the steps of the centre in space, passing ions at 60 keV, each direction across the field | frequencies of the NRL formulary, averaged over the time at each place | 0.995 and 0.990 ± 0.008, correlation of both 0.008 ± 0.006 | 10⁻² and 4 σ |
| atoms made in a gas that grows by e within the radius of gyration | quadrature over the angle of gyration | 0.988 ± 0.009. With the density at the centre 0.68 | 4 σ |
| ions in space with a wall 3 cm from the plasma, radius of gyration 2 to 4 cm | the same ions in space from birth to wall | 208 on the wall, 42 of them with the centre in the plasma, one with another end. Without the test of the ring 4, and 11 hit it later | 4 |
| atoms that leave a dense plasma | quadrature over the angle of gyration | 1.002 ± 0.003 | 4 σ |
| guiding centre after an exchange without flight | the one before | 5·10⁻⁴ | 5·10⁻³ of the minor radius |
| \(\sigma_{cx}\) | another fit of the data of Barnett [3] | within 3 % | 5 % |
| reactions in a cold plasma of D, T and ³He, each isotope fast, 50 to 200 keV in the centre of mass | density, speed and Table V of [2] | within 1·10⁻³, D-³He at 50 keV 3·10⁻³ | 4·10⁻³, interpolation in the energy |

- The error of the current belongs to the reference, which neglects the layer. Both values of the density support \(\sqrt\nu\), which gives 0.6 % for the second from the first.
- At 50 times the field two differences of the collisions remain. The orbits take the Coulomb logarithm at the present energy and with the Debye length of electrons and ions, the surface at birth and with that of the electrons alone. This makes the differences of the heat and half of that of the density. The other half is the diffusion in energy, by which an ion of the orbits lives longer.
- The fit of Lindsay and Stebbings lies up to 25 % above that of Barnett near 20 keV per mass number [3]. Losses by charge exchange have at least this error, besides that of \(n_0\).

## Against ASCOT5

The same births of a beam of 80 keV in a tokamak, in the same field and plasma, followed by `alpha_orbits` and by ASCOT5 until they are thermal or lost
([scripts and settings](../benchmarks/fast-orbits/README.md), [results](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/fast-orbits)).

| Step | Found |
|---|---|
| friction, diffusion of speed and pitch and Coulomb logarithm of protons on electrons and ions, 1 to 55 keV, three plasmas, `boozer_mc_rates` | equal within \(5\cdot10^{-6}\). Only the friction in MILCA has the term from the change of the logarithm with the speed, 0.1 % at 55 keV and 2 % at 1 keV in a plasma of 3 keV |
| orbits without collisions, 800 ions, 1 ms | every ion has the same fate in both codes, and is lost at the same time within 0.06 µs of 5 to 12 µs |
| collisions, guiding centres in both, 40000 ions each along and against the current | density, both pressures, current, heat of electrons and of ions over the plasma agree within 0.6 %, and within 0.8 % with other random numbers in MILCA, with errors of 0.1 to 0.3 %. The shells scatter as their errors allow |
| lost ions | 44.7 % in MILCA and 44.8 % in ASCOT5 against the current, difference 0.1 ± 0.15 % of the ions, and 0.3 ± 0.1 % of them more in MILCA along it, where 5 % are lost |
| energy of the ions when they are thermal | MILCA 1.9 % lower, 0.05 to 0.1 % of the energy of the beam. A collision over 0.2 % of its time carries an ion past \(\tfrac32T_i\). With a quarter of that time (`control%collision_share`) 40 ± 10 of the 59 eV are gone, where the square root of the time predicts 30 |
| gyration in ASCOT5, wall, 8000 ions against the current, classical diffusion in both | 43.8 % on the wall in MILCA, mean of 8 runs with other random numbers, and 43.9 % in ASCOT5, difference 0.1 ± 0.25 %. Energy lost 43.3 and 43.6 % of that of the beam, 0.3 ± 0.2 % lower in MILCA |
| the same without collisions, 1 ms | 28 ions reach the wall only in ASCOT5 and 4 only in MILCA, 0.30 ± 0.07 % of the energy, [explained below](#the-wall-within-a-radius-of-gyration) |
| charge exchange and ionisation of the atoms, wall, gyration in ASCOT5, no collisions, 24000 ions along the current, 1 ms | ions on the wall 880 ± 3 in MILCA, mean of 8 runs, and 883 in ASCOT5, atoms 1094 ± 9 and 1108. One run scatters by 8 and 26 |
| the same with collisions, 1 ms, 32000 ions | atoms on the wall 4.82 % in MILCA, mean of 8 runs, and 4.79 % in ASCOT5, difference 0.03 ± 0.13 %. Ions 0.12 ± 0.05 % fewer in MILCA, 3.09 and 3.20 %, and 0.08 ± 0.03 % fewer without the gas, so charge exchange is not the cause, [see below](#the-centre-of-first-order-with-collisions) |
| the same until they are thermal, 5760 ions, classical diffusion in both | on the wall as ions 5.5 % in both, as ions or atoms 44.3 % in MILCA, mean of 10 runs, and 45.2 % in ASCOT5, mean of 2, difference 0.8 ± 0.5 %. Energy 34.1 and 34.7 %, difference 0.55 ± 0.3 %. 0.66 ± 0.22 % of it arises within 1 ms, where six more runs of ASCOT5 lower it to 0.26 ± 0.13 %, so most of that is chance. 0.2 ± 0.4 % arises later |

The same for a beam of 55 keV hydrogen in the standard configuration of W7-X, born at 8000 or 32000 places, with the errors of the number of ions:

| Step | Found |
|---|---|
| without collisions, 5 ms, to the edge of the plasma, guiding centres in both, field of the same equilibrium file | 14.4 % lost in both, difference 0.0 ± 0.3 %. Finer tables of the field in MILCA change 0.0 ± 0.2 % |
| the same with the field of the coils in ASCOT5 | 15.7 %, 1.2 ± 0.35 % more than in MILCA |
| to a wall 10 cm outside, gyration against guiding centre in ASCOT5 | difference 0.0 ± 0.2 % |
| with collisions until they are thermal or at the edge, 32000 ions, guiding centres, field of the same file, mean of 8 runs of MILCA and 2 of ASCOT5 | 46.2 % in MILCA and 46.1 % in ASCOT5, difference 0.1 ± 0.2 %. Energy 40.3 and 40.2 %, difference 0.1 ± 0.15 % |
| to the wall with gyration in ASCOT5 and the field of the coils, 8000 ions, mean of 12 runs of MILCA and one of ASCOT5 | 44.7 % in MILCA and 44.3 % in ASCOT5, energy 38.3 and 38.0 %, differences 0.4 ± 0.55 % and 0.3 ± 0.4 % |
| to the wall, 32000 ions, first 2 ms with collisions and classical diffusion, guiding centres that hit the wall themselves in both (`wall_gyration = .false.`), field of the file inside of the plasma and of the coils outside in both, mean of 12 runs of MILCA and 5 of ASCOT5 | 12.73 % in MILCA and 12.66 % in ASCOT5, difference 0.07 ± 0.09 %. Energy 13.07 and 13.01 %, difference 0.07 ± 0.08 % |
| the same with the last gyration in front of the wall in MILCA | 12.89 %, 0.16 ± 0.02 % more than with the centre and 0.23 ± 0.09 % more than in ASCOT5. Energy 0.22 ± 0.08 % more |
| the same with gyration in both, 8000 ions, and the field of the coils everywhere in ASCOT5, mean of 3 runs | 12.4 %, 0.5 ± 0.2 % fewer than in MILCA. Without collisions 7.2 % against 6.9 %, one run each, difference 0.35 ± 0.3 % |

- The field of the coils is not that of the equilibrium file. Its part normal to the surfaces of the file is 0.04 % at \(s=0.1\) and 0.26 % at the edge (rms), and \(|\mathbf B|\) differs as much. Without collisions it makes up the difference within its error. With them ASCOT5 loses 45.8 % in both fields, one run each.
- Single ions often have another fate, 390 of 8000 within 5 ms and 12000 of 32000 with collisions, where the random numbers differ. Only the sums can be compared.
- The places of birth are the same for every seed, so that runs with other random numbers measure the difference of the codes. Single runs of MILCA to the wall lose between 43.2 and 45.6 %. Repeating them costs 4 minutes each on 32 cores and takes their part of the error away.
- An ion near the wall hits it with its ring before its centre does. This makes up the larger losses of MILCA against guiding centres in ASCOT5. Finer tables of the field (20 harmonics, 72, 96, 96 nodes), an error of 10⁻⁸ of the orbit and
  ions that may stay outside for 2 ms instead of 1 ms change them by 0.05 ± 0.1, 0.09 ± 0.09 and 0.002 ± 0.013 %.
- The run until the ions are thermal still has the error of a single run of ASCOT5 and no classical diffusion in MILCA. Its difference can be larger than 1 %. `w7x_field.py input WORK wall` prepares it with equal fields and guiding centres,
  which take seconds where the gyration takes minutes.
- The change between both fields at the edge is sharp in MILCA. On the grid of ASCOT5 it takes 1 % of the radius. Steps of 0.1 µs, enough up to the edge, lose 0.64 ± 0.13 % fewer ions there in 2 ms than those of 0.02 µs, and 5 ns change nothing more (12.75 %).
- The gyrating particle of ASCOT5 cannot be used in this joined field. With collisions it loses 1.6 ± 0.2 % fewer ions in 2 ms than its guiding centre, in the field of the coils it does not. The jump of the field within a gyration is suspected, which a field without a jump does not have.

A collision leaves the ion at its place and so moves the guiding centre, [(8) of the wall loads](wall-loads.md#collisions). `classical_diffusion = .true.` adds this classical diffusion, which ASCOT5 has by default. It is off by default,
runs on the CPU only and takes 15 % more time. In ASCOT5 it lowers the density and the current near the axis by 1 to 3 %. Without it in MILCA the shells of density, pressures and current along the current are
two to three of their standard errors apart, with it one to two. The sums over the plasma agree within 0.8 %, the lost ions within 0.3 % of the born ones. A third of the length of its steps changes neither.

### The wall within a radius of gyration

The wall of this tokamak is 3 cm from the plasma and the radius of gyration is 3.7 cm. Two effects of the gyration decide about ions there:

- Of 288 ions on the wall in ASCOT5 along the current, 33 had their centre inside of the plasma when they hit it. MILCA tested the wall only after the centre had left the plasma and lost 255. With [the test of the ring](#to-the-wall) it
  loses 285. Against the current with collisions this had lowered the energy lost by 0.5 %.
- The 28 ions without collisions are at the limit of the lost orbits, \(v_\parallel/v\) = 0.53 to 0.61. The guiding centre at birth is known to first order in the gyroradius. Its \(mv_\perp^2/2B\) is 0.4 % below the mean over four
  gyrations of the particle, and its canonical momentum 8·10⁻⁴ of the flux off. Orbits of guiding centres hit the wall for none of these ions with these values, for all 28 with the mean moment and the exact
  momentum, and for 2 with the exact momentum alone ([script](../benchmarks/fast-orbits/invariants.py), which follows the particle too and finds all 28 on the wall). This error, 0.3 % of the energy, is the limit of a
  first-order guiding centre at birth in a field of 2 T, and falls with the gyroradius. With collisions no more than this is left.

The same holds for charge exchange. \(n_0\) changes by a factor 30 within a fifth of the radius, 3 cm per e. With \(n_0\) at the centre MILCA had 7 % fewer atoms on the wall than ASCOT5, 1030 ± 9 against 1108.
The rates of both codes for the same plasma agree within 10⁻⁴ for the exchange and 4·10⁻³ for the ionisation.
ASCOT5 takes the coefficients of Suzuki et al. for 100 keV to 10 MeV per mass number also below 9 keV, where the fit does not hold (`suzuki.c`). The comparison therefore gives both codes the value at 10 keV there.

A smaller difference is there for guiding centres in both codes too: against the current with classical diffusion, 40000 ions, ASCOT5 loses 0.21 ± 0.07 % of the energy more than the mean of six runs of MILCA with other random numbers (43.4 and 43.2 %), and 0.06 ± 0.11 % more without the diffusion. The error takes one run of ASCOT5 to scatter as one of MILCA.
Steps of the centre of 0.5 mm instead of 1.8 mm change the energy lost in MILCA by 0.03 ± 0.04 %, so their length is not the cause.

### The centre of first order with collisions

Within 1 ms collisions decide about 586 of 32000 births in the tokamak with the wall 3 cm away. All others are lost always or never. [`chance.py`](../benchmarks/fast-orbits/chance.py) follows only
these many times, 30 times each in ASCOT5 and 40 to 160 times in MILCA. This needs 3 minutes and finds differences ten times smaller than one run of all births. Ions lost, in percent of all births:

| MILCA | less ASCOT5 (0.570 ± 0.006) |
|---|---|
| as it is | −0.053 ± 0.006 |
| no collisions, in both codes | +0.011 |
| collisions after every step of the orbit, error 10⁻⁸ | −0.041 ± 0.006 |
| collisions also on the way in front of the wall | −0.047 ± 0.007 |
| density and temperature at the particle instead of its centre | −0.046 ± 0.007 |
| steps of the classical diffusion 18 times shorter | −0.054 ± 0.007 |
| twice the harmonics and nodes of the field | −0.055 ± 0.007 |
| centre of second order at birth and in front of the wall | −0.025 ± 0.006 |
| the same, collisions after every step, error 10⁻⁸ | −0.014 ± 0.006 |

- Half the time step in ASCOT5 gives 0.578 ± 0.006. Of 7594 other births it loses 3 that MILCA keeps, 0.03 ± 0.016 % of all births.
- MILCA changes between the particle and its centre at birth and where the ring comes near the wall. It takes \(mv_\perp^2/2B\) as the moment, which oscillates by 0.8 % within a gyration. With the term of the next order
  (R. G. Littlejohn, J. Plasma Phys. 29, 111 (1983)) 0.02 % are left. The trial takes this moment and the surface with the exact canonical momentum. Most of the difference is this error, a smaller part the time between collisions.
- Both changes are needed. With the better centre at birth alone the difference is −0.005 ± 0.006, but without collisions MILCA then loses 0.042 % too many. This agreement is a compensation.
- With the better centre MILCA still loses 11 passing ions without collisions that ASCOT5 keeps. Followed as particles in splines of the file, they stay 0.3 to 3.4 mm away from the wall for 1 ms. With twice the
  harmonics and nodes 4 of them and one other are left, so that this is mostly an error of the chart.
- The better centre is not in the program. The trial takes the flux of a tokamak, and a stellarator needs the second order of the place without a symmetry. The rest of 0.014 to 0.023 % of the births, 0.4 to 0.7 % of the lost ions, has no shown cause.

## Width of the orbits

2 MW of deuterium at 75 keV, 42 % of the ions born on trapped orbits, in the tokamak of `examples/fast-orbits` with \(R=1.7\) m, minor radius 0.6 m, elongation 1.5, 2 T and \(\iota=0.95\) to 0.3:

| | surface | orbits, 10 times the field | orbits | orbits with atoms |
|---|---|---|---|---|
| heat of electrons, MW | 0.817 | 0.825 ± 0.010 | 0.640 ± 0.006 | 0.542 ± 0.005 |
| heat of ions, MW | 1.074 | 1.043 ± 0.012 | 0.851 ± 0.008 | 0.790 ± 0.008 |
| thermal energy, MW | 0.095 | 0.093 ± 0.002 | 0.074 ± 0.002 | 0.071 ± 0.001 |
| prompt loss, MW | | 0.025 | 0.367 | 0.367 |
| later loss, MW | | 0.0004 | 0.053 | 0.037 |
| charge exchange, MW | | | | 0.179 |
| fast ions, 10²⁰ | 0.109 | 0.115 ± 0.001 | 0.095 ± 0.001 | 0.087 ± 0.001 |
| current density over the volume | 1 | 0.60 ± 0.02 | 0.50 ± 0.01 | 0.48 ± 0.01 |

The wall matters most for ions that only touch the edge. In the tokamak of `examples/fast-orbits/wall.nml`, 80 keV along the current and against it, 1.82 MW absorbed, 1000 ions ([script](../examples/fast-orbits/wall-table.sh)):

| Lost, MW | last closed surface | wall |
|---|---|---|
| along the current, wall 10 cm outside | 0.088 ± 0.01 | 0 |
| against, wall 3 cm outside | 0.79 ± 0.03 | 0.78 ± 0.03 |

The surface model is right for the heat where the width of the orbits is small. Its current is too large by the trapped ions in any case, which `neutral_beam` states as its model error. The atoms
fall from 3·10¹⁶ m⁻³ at the edge to 10¹³ m⁻³ in the core, an assumption of the example.

## Limits and cost

- Without `wall_file` the wall is the last closed surface. Ions that leave it and come back count as lost. An ion whose centre is born outside is lost at birth without it.
- The plasma does not rotate, atoms of the edge are at rest, and the density of the atoms is a function of \(\rho\). Fast ions do not react with each other.
- The ionisation of an atom below 10 keV per mass number has the stopping cross section at 10 keV, where the fit begins.
- Toroidal Alfvén waves and turbulence do not move the ions.
- Collisions move the guiding centre only with `classical_diffusion`, on the CPU ([effect](#against-ascot5)).
- The rounding of a marker depends on the others that its thread advances together. Single ions of two runs therefore differ after some collisions, and the sums within their standard errors. A run on one thread is reproducible.
- A deuteron of 75 keV in the example costs 0.14 s of one core on an EPYC 9455 (2000 ions in 8.7 s on 32 threads), and 20000 ions take 52 s on an RTX PRO 6000 with 16 threads. 4000 ions give the prompt loss to 1 %, later losses to 6 %, the total heat to 1 % and that of one of 20 shells to 2 to 8 %.
- An ion that crosses the edge until it is thermal, with the wall 10 cm away, costs 0.3 s of one core of an Apple M3 Ultra, most of it outside of the plasma.

## Sources

1. R. K. Janev and J. J. Smith, Cross sections for collision processes of hydrogen atoms with electrons, protons and multiply charged ions, Atomic and Plasma-Material Interaction Data for Fusion 4, IAEA (1993), 2.3.1.
2. H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992), [doi](https://doi.org/10.1088/0029-5515/32/4/I07).
3. P. Swaczyna et al., [arXiv:2411.13174](https://arxiv.org/abs/2411.13174), (A1) and its discussion.
