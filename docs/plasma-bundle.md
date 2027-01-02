# Plasma bundle: one plasma in one directory

A bundle is a directory with the file `bundle.nml` and the files it names. It holds equilibrium, coils, walls, profiles, sources, beams, launchers and
antennas of one plasma at one time, with one unit and one sign convention for each quantity. Who has such a directory needs no knowledge of MILCA's other inputs.

```sh
milca_bundle check examples/bundle/tokamak                         # read, test, list
milca_bundle import equilibrium.eqdsk DIRECTORY --cocos 2          # from a G-EQDSK file
milca_bundle import plasma.nc DIRECTORY --time 12.5                # from an IMAS file
milca_bundle export DIRECTORY plasma.nc                            # to an IMAS file
milca_bundle run DIRECTORY RESULTS                                 # all models that apply, with a report
milca_bundle compare RESULTS OTHER                                 # two runs, or a run and another code
```

`import` takes several files at once, a G-EQDSK, IMAS or VMEC `wout` file and walls in the STL format. Wherever a bundle is read, an IMAS file can take its place.

The open standard is the data dictionary of IMAS [1] in the NetCDF files of imas-python [2]. `bundle.nml` exists because such a file can be written by hand and read
in a diff. It adds nothing that the dictionary does not have, except the errors of beams and launchers as relative numbers, the name of a G-EQDSK, `wout` or STL file, and `rho_boundary`.

## Units

SI: m, s, kg, A, T, W, Hz, Pa, Wb. Exceptions: temperatures and energies of particles in eV, charges in units of e, masses in mass numbers, angles in rad.
Profiles are lists at the nodes `rho` from 0 to 1, \(\rho=\sqrt{\Phi/\Phi_b}\) with the toroidal flux \(\Phi\). Between the nodes they are linear.

## Groups of bundle.nml

The file is a Fortran namelist. An unknown group or variable is an error. Groups marked * can be repeated. A list may have up to 1001 values.

| Group | Variable | Meaning | Unit | Without it |
|---|---|---|---|---|
| `&bundle` | `version` | 1 | | error |
| | `device` | `'tokamak'` or `'stellarator'` | | error |
| | `title`, `source`, `licence` | what, from where, who may use it | | empty |
| | `time` | time of the plasma | s | 0 |
| `&equilibrium` | `file` | G-EQDSK or VMEC `wout`, path from the directory of `bundle.nml` | | |
| | `format` | `'eqdsk'` or `'wout'` | | from the content |
| | `cocos` | [convention](#sign-conventions) of a G-EQDSK file, 1 to 8 or 11 to 18 | | error |
| | `rho_boundary` | \(\rho\) of the profiles at the boundary of a `wout` file, if it holds only the inner part of the plasma | | 1 |
| `&coils` | `file` | coils in the format of MAKEGRID | | |
| | `currents` | factor of each group of coils, `EXTCUR` of VMEC: coil current = factor times fourth column | | 1 |
| `&wall` * | `name` | | | |
| | `r`, `z` | corners of a closed polygon | m | |
| | `file`, `format` | instead: `'polygon'` with R and Z in each line or `'stl'` with Cartesian x, y, z | m | |
| `&profiles` | `rho` | nodes from 0 to 1, at least 4 | | |
| | `density`, `temperature` | electrons | m⁻³, eV | error |
| | `density_error`, `temperature_error` | one standard deviation | m⁻³, eV | unknown |
| | `zeff` | effective charge. With ions it is only compared | | from the ions |
| | `potential` | electrostatic potential | V | unknown |
| `&ion` * | `name`, `a`, `z` | mass number, charge of the nucleus | | error |
| | `density`, `temperature` | thermal ions | m⁻³, eV | error |
| | `charge` | mean charge | e | `z` |
| | `fast_density` | fast ions in addition to `density` | m⁻³ | 0 |
| | `rotation` | toroidal angular frequency, positive to larger \(\phi\) | rad/s | unknown |
| | `density_error`, `temperature_error` | one standard deviation | m⁻³, eV | unknown |
| `&source` * | `name` | such as `ec`, `nbi`, `ohmic`, `radiation`, `bootstrap_current`, `total` | | error |
| | `electrons`, `ions` | heating, losses negative | W/m³ | 0 |
| | `current` | \(\langle\mathbf j\cdot\mathbf B\rangle/B_0\) | A/m² | 0 |
| | `particles` | electrons | m⁻³s⁻¹ | 0 |
| `&beam` * | `name`, `a`, `z` | neutral beam, mass number and nucleus | | 2, 1 |
| | `energy`, `power` | full energy, launched power | eV, W | error |
| | `shares` | shares of the power at E, E/2, E/3 | | 1, 0, 0 |
| | `energy_error`, `power_error` | relative | | 0 |
| `&launcher` * | `name`, `mode` | electron cyclotron waves, `'O'` or `'X'` | | error |
| | `frequency`, `power` | | Hz, W | error |
| | `power_error`, `angle_error` | relative, absolute | 1, rad | 0 |
| `&beam`, `&launcher` | `position` | R, \(\phi\), Z of a point of the axis outside of the plasma | m, rad, m | error |
| | `toroidal_angle`, `poloidal_angle` | \(\alpha,\beta\) of eq. (1) | rad | 0 |
| | `radius`, `focus` | radius at 1/e² of the central power density at `position`, distance to the focus, 0 for parallel rays | m | 0 |
| `&antenna` * | `name`, `frequency`, `power`, `power_error` | ion cyclotron waves | Hz, W, 1 | error |

Direction of a beam or wave in the cylindrical components R, \(\phi\), Z at `position`:

$$\mathbf e=(-\cos\beta\cos\alpha,\ \cos\beta\sin\alpha,\ \sin\beta). \tag{1}$$

Two zeros point to the axis of the torus, positive angles to larger \(\phi\) and upwards.

## Sign conventions

The toroidal angle \(\phi\) is counter-clockwise seen from above, (R, \(\phi\), Z) is right-handed, for everything in `bundle.nml`, for coils and for STL files.

Files of equilibria keep their own convention. For VMEC it is part of the file. A G-EQDSK file does not say which one it has, so that `cocos` is mandatory. The number is that of
Sauter and Medvedev [3]:

| `cocos` | flux per | \(\psi\) for positive current | \(\phi\) seen from above | q for current along the field |
|---|---|---|---|---|
| 1, 11 | radian, turn | rises outwards | counter-clockwise | positive |
| 2, 12 | | rises | clockwise | positive |
| 3, 13 | | falls | counter-clockwise | negative |
| 4, 14 | | falls | clockwise | negative |
| 5, 15 | | rises | counter-clockwise | negative |
| 6, 16 | | rises | clockwise | negative |
| 7, 17 | | falls | counter-clockwise | positive |
| 8, 18 | | falls | clockwise | positive |

CHEASE writes 2, IMAS 11 up to version 3 of its dictionary and 17 from version 4. Of EFIT files, 1, 3, 5 and 7 are in use, which the signs of \(\psi\), current and q tell apart.

What a file reveals, and what the reader does with it:

| Property | Found by | Wrong statement |
|---|---|---|
| direction of \(\psi\) | sign of \((\psi_b-\psi_a)I_p\) | error, with the numbers that fit |
| \(\psi\) per radian or per turn | \(\oint\lvert\nabla\psi\rvert/(\mu_0R)\,dl=I_p\) at the boundary | error, with the number that fits |
| direction of \(\theta\) | sign of q | note, no effect |
| direction of \(\phi\) | coils, if there are any | error with coils, otherwise **not detectable** |

The last line is a property of the format. Without coils, only a beam, a wave or a rotation notices whether field and current are mirrored.

## What is refused

A bundle is read completely or not at all. Each message names the group and says what to change:

| Test | Refused |
|---|---|
| form | another version, unknown or repeated groups, unknown variables, lists of unlike lengths, gaps, numbers that are not finite, negative radii or errors of beams and launchers, missing files |
| units | temperature below 50 eV everywhere (keV), power below 1 kW (MW), energy below 1 keV, frequency outside of 1e9 to 1e12 Hz (1e6 to 1e9 Hz for antennas), angles above \(\pi\) (degrees), lengths above 100 m (mm) |
| G-EQDSK | cut or damaged file, axis or boundary outside of the grid, \(RB_\phi\) against the vacuum field, the table above |
| charge | ions and electrons differ by more than 5 % at any node |
| places | polygon or closed mesh that does not enclose the plasma, beam or launcher that starts inside of it |
| coils | \(\oint B_\phi R\,d\phi\) of the coils more than 10 % from that of the equilibrium or of opposite sign, unlike numbers of groups and currents |
| device | dependence on \(\phi\) in a tokamak |

Notes instead of errors: charge 0.5 to 5 %, `zeff` more than 5 % from the ions, pressure of the profiles more than 10 % from that of the equilibrium at \(\rho=0.5\),
current at the boundary more than 2 % and field of the coils more than 1 % from the stated value.

A test of a million triangles takes 0.6 s. A mesh that is not closed gives a note with the part of all directions from the magnetic axis that end on it, because a single tile or a wall with ports is no error.
A solid wall with an inner and an outer surface counts as 0 %, because the two surfaces cancel. It is then not tested against the plasma. Its inner surface alone is.

Not tested: whether poloidal field coils hold the equilibrium.

## Run

`milca_bundle run BUNDLE RESULTS` copies the bundle to `RESULTS/input`, writes the input of each program of MILCA next to it, runs the program and collects what it
prints. Each program can be run again from there with its own input.

| Model | Needs | Result |
|---|---|---|
| `account` | equilibrium | volume, and with profiles: thermal energy, mean density, bremsstrahlung, D-T power, integral of each source |
| `nested_equilibrium` | G-EQDSK | equilibrium with nested surfaces as `wout`, for the models below that need one |
| `neutral_beam` | profiles, ions, `&beam` of hydrogen | shine-through, heat, current, torque and pressures of fast ions |
| `ec_heating` | profiles, `&launcher` | absorbed part and its place |
| `neutron_load` | D and T, tokamak, `&wall` as polygon | largest, mean and smallest load |
| `mhd_stability` | `wout` | growth rate of ballooning modes at \(\rho\) = 0.3, 0.5, 0.7, 0.8, 0.9 |
| `neoclassical_surfaces` | `wout`, profiles, ions | bootstrap current from [drift kinetics](bootstrap-current.md#drift-kinetics) at \(\rho\) = 0.3, 0.5, 0.7 |
| `alpha_orbits` | `wout`, D and T | only its input: hours of processor time. In three dimensions the same holds for `neoclassical_surfaces` |

A model that does not apply or fails is listed with the reason. No model of ion cyclotron waves is run. The chart of a G-EQDSK file ends at 99 % of the poloidal
flux, as a separatrix has no regular chart. All integrals and powers refer to the plasma inside of it, and `boundary in rho of the bundle` says where it lies.

The drift-kinetic equation takes each thermal ion of the bundle as a species of its own, with its charge, mass, density and temperature, up to 12. The densities of the ions are
scaled together so that their charge is that of the electrons, because fast ions are no species here. An ion below 1e-9 of the electrons is left out. The cost grows with the
square of the number of species: five ions of STEP take 17 minutes on 32 cores with the errors, one kind of ions seconds. The report states the error of the model as not known.

The errors in `&profiles` are applied to all species together, those in `&ion` to that ion alone and independently. An ion with a `temperature_error` of its own does not follow that of the electrons.
The errors of single ions enter the integrals of `account`. The other programs take one relative error for the density and one for the temperature, so that they see those of `&profiles` only.

Cost for the example: 10 minutes on 16 cores, nearly all of it for the bootstrap current with four kinds of ions.

## Results

`RESULTS` holds `report.md` for reading, `results.nml` for programs and `ledger.txt`, the [account of power and particles](power-ledger.md).
Another code takes part with a `results.nml` and the bundle in `input`:

```text
&run version = 1, code = 'name of the code' /
&result
  model = 'account', name = 'thermal energy', unit = 'MJ'
  value = 378.9, numerical = 0.02, input = 24.0, model_error = 0
/
&curve
  model = 'neutral_beam', item = 'tangential', name = 'driven current', unit = 'A/m^2'
  rho = 0.1 0.5 0.9, y = 1.5e5 6.0e4 1.0e4
/
```

`item` is the name of the beam, launcher or wall. The errors are standard deviations: `numerical` from grids and samples, `input` from the errors in the bundle,
`model_error` from what the model leaves out. A missing one means not known, and not zero.

`compare` lists first what the two inputs do not share, then for each quantity in both the difference and the sum of the errors of both sides. Errors of the
input count only if the inputs differ, errors of the models only if the codes differ.

| Verdict | Difference | Errors of both |
|---|---|---|
| agree | within the errors | at most 1 % |
| DIFFER | above the errors | all known |
| undecided | otherwise | above 1 %, or one is not known |

## IMAS

Written is version 4.1.1 of the dictionary, read are versions 3 and 4.

| Bundle | IDS and path |
|---|---|
| `&equilibrium` | `equilibrium`: `profiles_2d.psi` (R, Z), `profiles_1d`, `global_quantities`, `boundary.outline`, `vacuum_toroidal_field`, in COCOS 17 |
| `&profiles`, `&ion` | `core_profiles.profiles_1d`: `grid.rho_tor_norm`, `electrons`, `ion.element`, `density_thermal`, `density_fast`, `z_ion_1d`, `rotation_frequency_tor`, `phi_potential`, `*_error_upper` |
| `&source` | `core_sources.source` with the index of its identifier, `j_parallel` with \(B_0\) of the equilibrium |
| `&beam` | `nbi.unit`: `energy`, `power_launched`, `beam_power_fraction`, `beamlets_group.position`, `tangency_radius`, `direction`, `angle` (positive upwards), `width_horizontal` \(=2\,\)`radius` |
| `&launcher` | `ec_launchers.beam`: `launching_position`, `steering_angle_pol` \(=\operatorname{atan2}(-e_Z,-e_R)\), `steering_angle_tor` \(=\arcsin e_\phi\), `spot.size`, `phase.curvature` |
| `&antenna` | `ic_antennas.antenna`: `frequency`, `power_launched` |
| `&wall` with a polygon | `wall.description_2d.limiter.unit.outline` |
| `&wall` with a mesh | `wall.description_ggd`, one for each mesh: points and triangles of `grid_ggd.space` in x, y, z |
| `&coils` | `coils_non_axisymmetric.coil`: straight `conductor.elements` in \(R,\phi,Z\), current in A for one turn |
| `&equilibrium` with a `wout` file | `equilibrium`: `grids_ggd` with 24 surfaces, 48 poloidal angles and 24 toroidal angles per period in \(R,\phi,Z\), hexahedra between them, `time_slice.ggd.b_field_*` at the points, `profiles_1d` with \(\psi,\Phi,q,p\) |

The dictionary has no place for the Fourier coefficients of a `wout` file, so that `import` does not rebuild the equilibrium from its points and says so. Give it the `wout` file together
with the IMAS file. Coils and meshes of an IMAS file become files of MAKEGRID and STL in the bundle. Not read: units of a beam with several groups of beamlets beyond the first one.
Files without the nuclear charge get it from name or mass, grids that leave out the axis or the edge are continued there, both with a note.
An IMAS file whose content has another convention than its version demands is refused, and `--cocos` states the one it has.

## Verification

`plasma_bundle` ([test](../test/test_plasma_bundle.f90)) uses an exact solution of the Grad-Shafranov equation [4] with known current, safety factor and signs:

| Statement | Measured | Limit | Origin of the limit |
|---|---|---|---|
| 16 conventions times 16 times both signs of current and field, 1024 conversions | 1.6e-16 | 4.4e-15 | roundings |
| each of 256 pairs of true and stated convention accepted or refused as in the table above | all | all | |
| current from the field at the boundary, 129 × 129 points | 2.0e-5 | 5.1e-5 | difference to 65 × 65 points, second order |
| text written and read | 0 | 0 | 17 digits |
| G-EQDSK written and read | 5e-10 | 4e-9 | ten digits of the format, boundary in m |
| IMAS written and read, both signs of current and field | 1.4e-16 | 1e-13 | roundings |
| coils with 3 and 4 points and two meshes of unlike size through IMAS, then through files of MAKEGRID and STL | 9e-16 m, 0 | 6e-15 m, 0 | roundings of \(R,\phi\) |
| field at the exported points of a circular torus: toroidal and poloidal flux against \(\Phi\) and \(\psi\) of the profiles, both signs of \(q\) | 1e-15 | 2e-3, 5e-3 | trapezoid rule |
| volume of the exported cells | 2.9e-3 | 4e-3 | 48 chords |
| 38 damaged bundles and 21 damaged G-EQDSK files | all refused, each message on a bundle names the cause | | |

[Independent readers](../benchmarks/bundle/README.md) share no code with the reader and writer here:

| Statement | Relative difference | Limit |
|---|---|---|
| imas-python [2] validates all eight IDS of the export and returns the profiles | 0 | 1e-15 |
| direction of the wave, tangency radius and sense of the beam from the definitions in the dictionary | 2e-16 | 1e-15 |
| corners of coils and of a mesh, m | 2e-15, 0 | 1e-14, 0 |
| quasi-axisymmetric reactor [13]: edge against the Fourier series of the file, m | 7e-15 | 1e-9 |
| its field strength against that of VMEC, interpolated between half-mesh surfaces | 6.2e-5 | 1e-3 |
| its volume in tetrahedra against VMEC, 48 chords | 3.6e-3 | 1e-2 |
| the plasma turned into 16 conventions by OMAS [5] and imported | 2.7e-10 | 1e-9 |
| ITER hybrid scenario of CHEASE [6, 7] in COCOS 2, 11 (current and field turned) and 17 | 3.1e-10 | 1e-8 |
| the same as IMAS file of CHEASE | 3.6e-10 | 1e-8 |
| STEP flat top of JETTO [8] as IMAS file | 1.7e-10 | 1e-8 |

A `wout` file of a circular tokamak, written by the test, is accepted with the coils and refused with the opposite field. Checked once by hand with HSX and 18 rectangular coils of
the current \(2\pi RB_\phi/(18\mu_0)\): the same.

Meshes: a closed torus in both forms of STL gives no note. With one of 1152 quadrangles missing, the note states the part of the directions through the hole within 5 % of its
solid angle. Half a torus and turned triangles are noted, a torus inside of the plasma is refused.

Shared by all of these are the definitions of the dictionary and of COCOS. The IMAS file of STEP states version 4 of the dictionary (\(\psi\) falls for positive current), its
\(\psi\) rises from -28.7 to 0 Wb at +21.2 MA, which is the convention of version 3. The reader refuses it until `--cocos 11` is given.

A comparison with measurements does not apply: this is an exchange format, no model. Measurements belong to the models that `run` calls.

`bundle_run` ([test](../test/test_bundle_run.f90)) uses the same exact solution with profiles that give its pressure:

| Statement | Measured | Limit | Origin of the limit |
|---|---|---|---|
| volume and thermal energy against the exact integrals | 1.5e-8, 1.4e-4 | 1e-4, 3e-4 | splines of \(\psi\), straight lines between 41 nodes |
| D-T power at 10 keV against the table of Bosch and Hale [9] | 1.5e-4 | 6e-4 | four digits of the table |
| bremsstrahlung of hydrogen at 1 keV against \(5.35\cdot10^{-37}n^2T^{1/2}\) | 4.6e-3 | 1e-2 | collisions between electrons |
| input of `nested_equilibrium` for both signs of current and field: iota, pressure, boundary | 5e-6, 1e-5, 1.4e-5 | 2e-4 | interpolation of the grid |

`compare` names each of nine parts of the input, changed by 1 % in one of two bundles, and nothing else.

`plasma_bundle` checks the input of the drift-kinetic equation for deuterium and carbon whose share rises outwards, with fast ions: density, temperature and their gradients of each ion,
scaled to the charge of the electrons, within the limits of the differences over two of 40 steps.

`bundle_routes` ([test](../test/test_bundle_routes.f90)) runs the example from its G-EQDSK file and from the `wout` file that `nested_equilibrium` makes of it, so that the
models read another file through another chart: 22 numbers differ by at most 4.1e-6, within the numerical errors that the runs state, and 12 profiles by at most
1.1e-4 (root mean square). The models themselves are the same in both runs.

Against other codes on the same bundle ([scripts](../benchmarks/bundle/README.md)):

| Plasma | Quantity | MILCA | Other | Difference [%] | Errors of both [%] | Verdict |
|---|---|---|---|---|---|---|
| exact equilibrium, TORAX | volume [m³] | 670.90 | 670.89 | 0.0006 | 0.0025 | agree |
| | thermal energy [MJ] | 378.87 | 378.88 | 0.004 | 0.040 | agree |
| | mean density [10¹⁹ m⁻³] | 8.1800 | 8.1805 | 0.006 | 0.011 | agree |
| | D-T power [MW] | 790.08 | 790.26 | 0.02 | 0.54 | agree |
| | bremsstrahlung [MW] | 12.732 | 13.247 | 3.9 | not known | undecided |
| | \(\langle j\cdot B\rangle\) at 0.3, 0.5, 0.7 [10⁶ T A/m²] | 1.306, 1.644, 1.852 | 1.204, 1.518, 1.719 | 7.8, 7.7, 7.2 | not known | undecided |
| STEP flat top, TORAX | volume | 708.08 | 703.71 | 0.62 | 0.04 | DIFFER |
| | thermal energy | 611.30 | 608.88 | 0.40 | 0.03 | DIFFER |
| | mean density | 15.277 | 15.277 | 0.0003 | 0.05 | agree |
| | D-T power | 1687.0 | 1703.3 | 0.96 | 0.60 | DIFFER |
| | bremsstrahlung | 109.12 | 112.49 | 3.0 | not known | undecided |
| | \(\langle j\cdot B\rangle\) | 1.388, 1.416, 1.559 | 1.342, 1.393, 1.541 | 3.4, 1.7, 1.2 | not known | undecided |
| STEP flat top, file of JETTO | volume | 708.08 | 704.60 | 0.49 | not known | undecided |
| | \(\langle j\cdot B\rangle\) | 1.388, 1.416, 1.559 | 1.644, 1.716, 1.925 | 16, 17, 19 | not known | undecided |

- Integrals of the exact equilibrium agree with TORAX [10] within the errors of both. Shared are the input and, for the D-T power, the fit of Bosch and Hale.
- Bremsstrahlung: the cause is the relativistic correction. TORAX takes the fit of Stott, MILCA one with separate terms for ions and electrons. Both fits
  on the profiles of TORAX have the ratio 1.0403, which is the ratio of both results (1.0405). Which of them is closer to the exact radiation is not decided here.
- Bootstrap current: TORAX evaluates the formula of Redl. The same formula in MILCA gives 1.207 at \(\rho=0.3\) on the exact equilibrium, 1.204 comes from TORAX. The rest is the
  difference between the formula and the drift-kinetic equation, which agrees with NEO-2 and SFINCS to [1 %](bootstrap-current.md#comparison-with-sfincs-and-neo-2).
- STEP: independent contours of \(\psi\) enclose 708.09 m³. MILCA lies 0.002 %, TORAX 0.6 % and the file of JETTO 0.5 % below. TORAX also takes its own
  charges of the impurities and one ratio of D to T for all radii, so that its energy and power do not belong to quite the same plasma.
- STEP: five ions of their own, D, T, He, Ar and Xe, raise the current of drift kinetics by 15, 12 and 6 % over one kind of ions with the same charge and pressure, because like
  ions damp no flow that they share. The formula of Redl with [the collisions of hydrogen with all ions](bootstrap-current.md#model) gives 1.456, 1.510 and 1.621, which is 5, 7 and 4 % above.
  Deuterium with carbon agrees with SFINCS within [0.5 %](bootstrap-current.md#several-kinds-of-ions). SFINCS decides nothing for STEP itself yet: with 180 polynomials and 9 speeds the fluxes of D, T, He
  and Ar at \(\rho=0.3\) are within 3 % of MILCA at 61 angles and 6 % at 91, while its current falls from 1.31 to 0.56 and its electrons carry another charge than its ions
  ([script](../benchmarks/bundle/several_ions.py)).
- STEP: **the current of JETTO is not explained**. It lies 18 to 23 % above drift kinetics and 13 to 19 % above the formula. The file does not name the
  model behind it, the paper of the scenario [11] does in section 3.6: NCLASS [12], equations of fluid moments with fitted viscosities. Its error in this plasma is not known.

## Sources

1. IMAS data dictionary, [github.com/iterorganization/IMAS-Data-Dictionary](https://github.com/iterorganization/IMAS-Data-Dictionary), CC BY-ND 4.0. F. Imbeaux et al., Nucl. Fusion 55, 123006 (2015).
2. imas-python 2.3.1, [github.com/iterorganization/IMAS-Python](https://github.com/iterorganization/IMAS-Python), LGPL-3.0, run only.
3. O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184, 293 (2013).
4. L. S. Solov'ev, Sov. Phys. JETP 26, 400 (1968).
5. OMAS 0.95.2, [github.com/gafusion/omas](https://github.com/gafusion/omas), MIT.
6. H. Lütjens, A. Bondeson and O. Sauter, Comput. Phys. Commun. 97, 219 (1996).
7. J. Citrin et al., Nucl. Fusion 50, 115007 (2010). Files in TORAX, [github.com/google-deepmind/torax](https://github.com/google-deepmind/torax), Apache-2.0.
8. STEP flat top SPP-001 of OpenSTEP, CC BY 4.0, in the files of TORAX.
9. H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992).
10. TORAX 2.0.0, [github.com/google-deepmind/torax](https://github.com/google-deepmind/torax), Apache-2.0, run only. J. Citrin et al., arXiv:2406.06718 (2024).
11. E. Tholerus et al., Nucl. Fusion 64, 106030 (2024), [arXiv:2403.09460](https://arxiv.org/abs/2403.09460). OpenSTEP names it as the source of SPP-001.
12. W. A. Houlberg, K. C. Shaing, S. P. Hirshman and M. C. Zarnstorff, Phys. Plasmas 4, 3230 (1997).
13. M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022). Test file of [SIMSOPT](https://github.com/hiddenSymmetries/simsopt) 1.8.1, MIT.
