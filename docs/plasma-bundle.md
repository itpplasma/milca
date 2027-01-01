# Plasma bundle: one plasma in one directory

A bundle is a directory with the file `bundle.nml` and the files it names. It holds equilibrium, coils, walls, profiles, sources, beams, launchers and
antennas of one plasma at one time, with one unit and one sign convention for each quantity. Who has such a directory needs no knowledge of MILCA's other inputs.

```sh
milca_bundle check examples/bundle/tokamak                         # read, test, list
milca_bundle import equilibrium.eqdsk DIRECTORY --cocos 2          # from a G-EQDSK file
milca_bundle import plasma.nc DIRECTORY --time 12.5                # from an IMAS file
milca_bundle export DIRECTORY plasma.nc                            # to an IMAS file
```

`import` takes several files at once, a G-EQDSK, IMAS or VMEC `wout` file and walls in the STL format. Wherever a bundle is read, an IMAS file can take its place.

The open standard is the data dictionary of IMAS [1] in the NetCDF files of imas-python [2]. `bundle.nml` exists because such a file can be written by hand and read
in a diff. It adds nothing that the dictionary does not have, except the errors of beams and launchers as relative numbers and the name of a G-EQDSK, `wout` or STL file.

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
| places | polygon that does not enclose the plasma, beam or launcher that starts inside of it |
| coils | \(\oint B_\phi R\,d\phi\) of the coils more than 10 % from that of the equilibrium or of opposite sign, unlike numbers of groups and currents |
| device | dependence on \(\phi\) in a tokamak |

Notes instead of errors: charge 0.5 to 5 %, `zeff` more than 5 % from the ions, pressure of the profiles more than 10 % from that of the equilibrium at \(\rho=0.5\),
current at the boundary more than 2 % and field of the coils more than 1 % from the stated value.

Not tested: whether an STL mesh is closed and encloses the plasma, and whether poloidal field coils hold the equilibrium.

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

Not exported, with a note: a VMEC equilibrium, coils and STL meshes. Not read: units of a beam with several groups of beamlets beyond the first one.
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
| 38 damaged bundles and 21 damaged G-EQDSK files | all refused, each message on a bundle names the cause | | |

[Independent readers](../benchmarks/bundle/README.md) share no code with the reader and writer here:

| Statement | Relative difference | Limit |
|---|---|---|
| imas-python [2] validates all seven IDS of the export and returns the profiles | 0 | 1e-15 |
| direction of the wave, tangency radius and sense of the beam from the definitions in the dictionary | 2e-16 | 1e-15 |
| the plasma turned into 16 conventions by OMAS [5] and imported | 2.7e-10 | 1e-9 |
| ITER hybrid scenario of CHEASE [6, 7] in COCOS 2, 11 (current and field turned) and 17 | 3.1e-10 | 1e-8 |
| the same as IMAS file of CHEASE | 3.6e-10 | 1e-8 |
| STEP flat top of JETTO [8] as IMAS file | 1.7e-10 | 1e-8 |

A VMEC `wout` file has no test in the repository. Checked once by hand with HSX and 18 rectangular coils of the current \(2\pi RB_\phi/(18\mu_0)\): accepted, with opposite current refused.

Shared by all of these are the definitions of the dictionary and of COCOS. The IMAS file of STEP states version 4 of the dictionary (\(\psi\) falls for positive current), its
\(\psi\) rises from -28.7 to 0 Wb at +21.2 MA, which is the convention of version 3. The reader refuses it until `--cocos 11` is given.

A comparison with measurements does not apply: this is an exchange format, no model.

## Sources

1. IMAS data dictionary, [github.com/iterorganization/IMAS-Data-Dictionary](https://github.com/iterorganization/IMAS-Data-Dictionary), CC BY-ND 4.0. F. Imbeaux et al., Nucl. Fusion 55, 123006 (2015).
2. imas-python 2.3.1, [github.com/iterorganization/IMAS-Python](https://github.com/iterorganization/IMAS-Python), LGPL-3.0, run only.
3. O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184, 293 (2013).
4. L. S. Solov'ev, Sov. Phys. JETP 26, 400 (1968).
5. OMAS 0.95.2, [github.com/gafusion/omas](https://github.com/gafusion/omas), MIT.
6. H. Lütjens, A. Bondeson and O. Sauter, Comput. Phys. Commun. 97, 219 (1996).
7. J. Citrin et al., Nucl. Fusion 50, 115007 (2010). Files in TORAX, [github.com/google-deepmind/torax](https://github.com/google-deepmind/torax), Apache-2.0.
8. STEP flat top SPP-001 of OpenSTEP, CC BY 4.0, in the files of TORAX.
