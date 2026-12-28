---
title: Nonlinear MHD
---

## Steady islands in a torus

A circular torus carries a fixed external field with a 2/1 island:

$$
\begin{aligned}
-\nabla\cdot(K\nabla p)&=S,\qquad J\times B=\nabla p,\qquad \nabla\cdot J=0,\\
J_\parallel&=-\sigma_\parallel b\cdot\nabla\Phi,\qquad B=B_\mathrm{ext}+B_p,\qquad \nabla\times B_p=J,
\end{aligned} \tag{1}
$$

in units with \(\mu_0=1\), with \(K=\chi_\parallel bb+\chi_\perp(I-bb)\), plasma
current \(J\) and external field \(B_\mathrm{ext}\). MILCA solves (1)
for the full field, or its
[reduced-MHD form](https://github.com/itpplasma/milca/blob/main/docs/reduced-mhd-nn2.md)
\(B=B_\mathrm{ext}+\nabla u\times B_\mathrm{ext}\).

```sh
island_heat     RATIO NR ORDER MODES NPHI
island_pressure RATIO NR ORDER MODES S0 SIGMA_PAR [P_B [SIGMA_PAR/SIGMA_PERP [full|reduced [CHI_PERP SHIFT [VISCOSITY]]]]]
```

`RATIO` is \(\chi_\parallel/\chi_\perp\), `NR` the number of radial rings,
`ORDER` the element degree, `MODES` the highest toroidal mode number and `NPHI`
the number of toroidal planes. The heat source is
\(S=\)`S0`\(\,\chi_\perp e^{-(r/0.3a)^2}\) at distance r from the axis and minor
radius a. `P_B` is the wall pressure (default 0). `SIGMA_PERP` is a small
perpendicular conductivity that regularises the potential (default ratio
`RATIO`). The default model is `full`.
The reduced model with `CHI_PERP` prints the growth rates of the state nearest to `SHIFT`. With `VISCOSITY` it includes the
steady flow of a plasma of unit density instead. Both programs print profiles, the
second also the resonant field and the O and X points.

## Width of saturated islands

`island_widths` gives the width at which the island of each resonance stops growing, from the nested equilibrium alone and
in seconds:

```sh
nested_equilibrium --config neoclassical_tokamak.nml
island_widths island_widths.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/island_widths.nml) is a namelist `&islands`:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file | |
| `n`, `sidebands` | toroidal mode numbers n + k N_P, \|k\| <= `sidebands`, N_P the number of field periods | 1, 0 |
| `margin` | poloidal harmonics on both sides of the resonant ones | 5 |
| `boozer` | largest m and n/N_P of the Boozer angles, n = 0 for a tokamak | 24, 0 |
| `density`, `electron_temperature`, `ion_temperature`, `effective_charge` | profiles as coefficients in s in m^-3 and eV for the bootstrap current, none without a density | |
| `diffusivity`, `ion_mass` | in m²/s across the surfaces and in u. Switch on the [drift kinetics of the islands](https://github.com/itpplasma/milca/blob/main/docs/island-kinetics.md), minutes per resonance, which give the lost bootstrap current of narrow islands instead of `conduction` | 0, 2 |
| `helicity` | M of a quasi-symmetric field strength \(B(\theta-MN_P\varphi)\) | 0 |
| `conduction` | heat diffusivity across over along the field | 0 |
| `cells`, `shell` | radial cells, width of the relaxed shells in rho | 16, 0.01 |

With `diffusivity` the range contains islands that move with the electrons or the ions instead of the electric drift and the numerical error of their kinetics, and a second table gives the lost share of the bootstrap current over the width.

Each line has the width in rho, its range and the width `seed` from which the island grows if it does not start by itself.
An ideally unstable plasma has no such widths. The program then lists the resonances with their \(D_I\), positive where interchange modes are unstable, prints the lost shares and ends with an error.
The [rule](https://github.com/itpplasma/milca/blob/main/docs/resonance-range.md#saturated-island) agrees with simulations of cylinders, and of
circular tori without bootstrap current, within its range. The bootstrap current is that of quasi-symmetry. Increase `margin`, `sidebands` and `boozer` until the widths settle.

## Tearing mode up to saturation

`reduced_tearing` follows a tearing mode of a tokamak or stellarator through its growth to the saturated island,
in [reduced MHD](https://github.com/itpplasma/milca/blob/main/docs/reduced-mhd-nn2.md#evolution) with resistivity,
viscosity, heat conduction and bootstrap current. The equilibrium is a VMEC file. A loop voltage holds its
current and a heat source its pressure.

```sh
reduced_tearing tearing_evolution.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/tearing_evolution.nml) is a namelist `&evolution`:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file | |
| `mass_density` | kg/m^3 | |
| `resistivity`, `viscosity` | Ohm m, m^2/s | , 0 |
| `chi_parallel`, `chi_perp` | heat diffusivities in m^2/s, for an equilibrium with pressure | 0 |
| `density`, `electron_temperature`, `ion_temperature` | coefficients in s, the normalized toroidal flux, of n_e in m^-3, T_e and T_i in eV. Switch on the [bootstrap current](https://github.com/itpplasma/milca/blob/main/docs/reduced-mhd-nn2.md#bootstrap-current) and have to give the pressure of the equilibrium | 0 |
| `effective_charge` | of the ions | 1 |
| `growth` | 1/s, the linear mode is searched next to it. 0 starts from an island at `q` instead | 0 |
| `duration`, `outputs` | time in s, number of printed times | , 40 |
| `amplitude` | flux of the initial mode or island over that of the plasma | 1e-4 |
| `rings`, `degree`, `modes` | radial rings, element degree (1 to 3), highest toroidal mode number | 12, 2, 2 |
| `q` | rings are packed at this safety factor | 2 |
| `tolerance` | relative error of one time step | 1e-2 |
| `rotation` | coefficients in s of the angular frequency \(d\Phi/d\psi\) in rad/s, \(\Phi\) the electric potential, \(\psi\) the toroidal flux over \(2\pi\). A torque holds it. It and its derivative have to vanish at the edge | 0 |
| `error_field` | normal field in T at the edge with poloidal mode number `q` and n = 1 at the end of the run. It grows linearly from 0 | 0 |
| `field_file` | text file of the magnetic field at the last output of a tokamak, for [field lines and islands](https://github.com/itpplasma/milca/blob/main/benchmarks/island-width/torus.py) | none |
| `eigenvalues`, `near` | number of modes of the final state to print, those nearest to the growth rate `near` in 1/s | 0, 0 |

It prints the energy of the poloidal field in each toroidal harmonic, the phase of n = 1 and the number of time steps.
With `eigenvalues` it also prints growth rates and frequencies of small changes of the final state. If the evolution has
saturated, these tell whether the island is stable and how it oscillates around the saturated size.
With `modes = 1` a saturated island is far too large, so compare two values of `modes`.
In a stellarator `modes` also has to resolve the shape of the flux surfaces, otherwise the program stops.
Compare two values of `rings` as well. The energy of the island
[converges slowly](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#saturation-of-a-tearing-mode), 12 rings of degree 3 are within 3 %.

Use it for modes that the current drives. Without a flow along the field every displacement in a curved field compresses the plasma, which
suppresses modes driven by the pressure: an ideal mode of a tokamak with a rate of 2.0e3 1/s does not appear. `toroidal_evolution` has this flow.

A neoclassical tearing mode needs no other program. In
[this tokamak](https://github.com/itpplasma/milca/blob/main/examples/stability/neoclassical_tokamak.nml) the (2, 1) mode is
stable without bootstrap current (-8 1/s with 6 rings) and grows at 1.8e3 1/s with it:

```sh
nested_equilibrium --config neoclassical_tokamak.nml
reduced_tearing neoclassical_tearing.nml
```

## Vacuum response for JOREK

`jorek_vacuum` computes the vacuum response matrix that JOREK reads for
free-boundary runs:

```sh
jorek_vacuum boundary=boundary.txt out=starwall-response.dat modes=1 wall=1.2
```

Input is the `boundary.txt` of JOREK. `modes` is a comma-separated list of
\(n\ge1\), `wall` the radius of a circular ideal wall about the centroid of the
boundary, which `wall_r` and `wall_z` move. Without `wall` there is no wall.
`n_w` (default 64) must be at least the number of MPI tasks of the JOREK run. The growth rates of JOREK with this response are [not validated](gaps.html)
([benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/jorek-vacuum),
[specification](https://github.com/itpplasma/milca/blob/main/docs/jorek-vacuum-response.md)).

## Visco-resistive MHD in two dimensions

$$
\begin{aligned}
\partial_t\rho+\nabla\cdot(\rho v)&=\nabla\cdot(D\nabla\rho)+S_\rho,\\
\rho(\partial_tv+v\cdot\nabla v)&=J\times B-\nabla p+\nabla\cdot(2\nu E_v)-v\,\big(\nabla\cdot(D\nabla\rho)+S_\rho\big),\\
\partial_tB&=-\nabla\times E,\qquad E=-v\times B+\eta(T)(J-J_s),\qquad B=\nabla\times A,
\end{aligned} \tag{2}
$$

with the symmetric traceless velocity gradient \(E_v\), heat equations for the temperatures \(T\), heat conductivity
\(\chi_\parallel bb+\chi_\perp(I-bb)\), viscosity \(\nu\), particle diffusivity
\(D\), particle source \(S_\rho\) and driven current \(J_s\). States are axisymmetric or helically symmetric.
Fourier harmonics about such a state are available for linear spectra and for
nonlinear coupling
([design](https://github.com/itpplasma/milca/blob/main/docs/nonlinear-resistive-mhd.md),
[weak form](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-weak-form.md),
[discretisation](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-section.md)).

## Mode of one helicity in a cylinder

`helical_evolution` solves (2) for a mode (m, n) of a straight cylinder, from its growth to the saturated state:

```sh
helical_evolution helical_tearing.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/helical_tearing.nml) is a namelist `&helix`.
Minor radius, axial field at the wall, \(\mu_0\) and mass density are 1, so times count in Alfven times:

| Entry | Meaning | Default |
|---|---|---|
| `m`, `n` | mode numbers | 1, 1 |
| `r0` | length of the cylinder over 2 pi | 10 |
| `q0`, `q_width`, `q_power` | safety factor `q0 (1 + (r/q_width)^(2 q_power))^(1/q_power)` at uniform temperature. `q_width = 0` gives a current that follows the temperature | 0.9, 0, 1 |
| `beta_poloidal`, `edge_temperature` | poloidal beta, wall over axis temperature | 1, 0.05 |
| `heat_centre`, `heat_width` | edge of the heated region in poloidal flux and its width | 0.3, 0.1 |
| `lundquist`, `prandtl` | 1/resistivity, viscosity over resistivity | 1e6, 10 |
| `chi_perpendicular`, `chi_ratio`, `density_diffusion` | heat diffusivity, parallel over perpendicular, particle diffusivity | 2.4e-5, 1e6, 1e-6 |
| `isothermal` | hold the temperatures | `.false.` |
| `rings`, `degree`, `packing` | radial rings, element degree of the density, clustering of the rings at q = m/n | 16, 2, 3 |
| `growth` | the linear mode is searched next to this rate | 1e-3 |
| `seed` | largest velocity of the mode at the start | 1e-6 |
| `duration`, `output_step` | 0 stops after the linear rates | 0, 10 |
| `tolerance` | relative error of one time step | 1e-4 |
| `eigenvalues`, `near` | number of rates of the final state to print next to each of up to 8 values `near` | 0, 1e-5 |

It prints linear rates, the energy of the mode in magnetic field and flow over time, and the rates of small changes of
the final state. A rate marked `m` belongs to a cylinder m times as long. The state is saturated if the energy is
steady, and stable if no rate is positive. An island has one rate
next to zero, that of its rotation, which vanishes with a finer mesh. Only rates
next to `near` are found, so give several values from zero to above the linear rate. With 12 rings instead of the 8 of the example the energy of
the island is [within 0.5 % of reduced MHD](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#tearing-mode-of-a-cylinder-in-full-mhd). Compare two values of `rings`.

## Penetration of an error field

A static error field brakes the rotation of the plasma at its resonant surface. Above a threshold the rotation there stops
and the field opens an island. `reduced_tearing` with `rotation` and `error_field` follows this
([example](https://github.com/itpplasma/milca/blob/main/examples/stability/error_field.nml), equilibrium from
`nested_equilibrium --config rotating_tokamak.nml`). The last three columns of the output are the resonant flux as the normal field
\(m\psi/a\) in T, its phase and the rotation at the resonance in rad/s. The threshold is the field at which the rotation has fallen to
one half. It depends on the ramp if that is not slow against the viscous time \(a^2/(5.8\,\nu)\).

The model has no flow along the field, so `rotation` is the drift across it, and viscosity alone couples the
resonance to the edge.

## Mode of a circular torus

`toroidal_evolution` solves (2) for the toroidal mode number n of a torus with circular wall, first the axisymmetric state, then
growth rates and the evolution to the saturated state:

```sh
toroidal_evolution toroidal_tearing.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/toroidal_tearing.nml) is a namelist `&torus` in the
units of `helical_evolution`, with the axial field replaced by the toroidal field at the major radius `r0`. The entries of `&helix` keep
their meaning, without `eigenvalues` and `near`. In addition:

| Entry | Meaning | Default |
|---|---|---|
| `harmonics` | toroidal mode numbers 0, n, ..., `harmonics` n of the evolution, `duration = 0` stops after the linear rates | 2 |
| `equilibrium` | VMEC file of a torus with circular section, for example from `nested_equilibrium`. It replaces `r0`, `q0`, `q_width`, `q_power`, `beta_poloidal` and the heated region. `edge_temperature` times the axis pressure is added to the pressure | |
| `equilibrium_edge` | edge length of the triangles of the axisymmetric equilibrium | 0.1 |
| `field_file` | text file of the magnetic field at the last output, for [field lines and islands](https://github.com/itpplasma/milca/blob/main/benchmarks/island-width/torus.py) | none |

It prints the two rates next to `growth`, and over time the energies of field and flow in each toroidal mode number.

- `m` sets only the position of the finest rings. All poloidal mode numbers are included.
- Take `degree = 3`. With degree 2 the rate of the example is 30 % too low with 8 rings and 2 % with 12, with
  degree 3 it is 3.5 % and 0.06 %
  ([comparison](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#tearing-mode-of-a-torus-in-full-mhd)).
- Start from a small `seed`. A large one excites Alfven waves, which force short time steps.
- `the density or a temperature falls below zero` ends a run in which the mode has emptied or cooled a place completely. The resistivity is undefined there.
- The resistivity is \((T/T_0)^{-3/2}/S\) with the axis temperature \(T_0\) and `lundquist` \(S\). For a comparison with `mhd_stability` give that
  program the `conductivity` \((T/T_0)^{3/2}\). In an `equilibrium` from a file the source \(J_s\) carries the whole current.
- Heat and particle diffusion lower the rate of a pressure-driven mode.

## Mode of a stellarator

`stellarator_evolution` does the same for a VMEC equilibrium of any shape. Example, a rotating ellipse with four field periods:

```sh
nested_equilibrium --config rotating_ellipse_four.nml
stellarator_evolution stellarator_evolution.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/stellarator_evolution.nml) is a namelist `&evolution` in SI units:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file | |
| `mass_density`, `resistivity`, `viscosity` | kg/m³, Ωm, m²/s, uniform | |
| `pressure` | added to that of the equilibrium, in Pa | 0 |
| `isothermal` | the temperature stays that of the start | F |
| `chi_parallel`, `chi_perp`, `diffusion` | diffusivities of heat along and across the field and of particles, m²/s | 0 |
| `rings`, `sectors`, `degree` | mesh: rings, most edges on a ring (8, 16, 32, ...), degree of density and temperature, one less than that of the other fields | 8, 32, 3 |
| `q` | the rings are denser where the safety factor has this value | |
| `modes`, `period` | toroidal mode numbers 0, `period`, 2 `period`, ... up to `modes` | 2, 1 |
| `growth` | the mode with the rate next to this one is searched, in 1/s | |
| `duration`, `outputs` | time in s, 0 stops after the linear rate, and number of printed times | 0, 40 |
| `seed` | largest velocity of the mode at the start over the Alfvén speed | 1e-6 |
| `tolerance` | relative error of a time step | 1e-4 |

It prints the growth rate, and over time the change of the magnetic energy in the harmonics of the equilibrium (multiples of the field periods), the magnetic
energy in all other harmonics and the kinetic energy of each toroidal mode number. The second one is the energy of the island.

- Choose `growth` 10 to 30 % above the expected rate. The solves fail next to the rate itself, and the program says so.
- `modes` has to include the harmonics of the equilibrium itself and those that couple to the mode. With four field periods the equilibrium has n = 4 and 8, and
  n = 1 couples to 3, 5, 7 and 9: `modes = 5` gives a [rate](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#tearing-mode-of-a-rotating-ellipse-in-full-mhd) 0.8 % higher than `modes = 9`.
- An evolution needs `modes` of at least the number of field periods plus 2 `period`, and the program stops below that. With four field periods and
  `modes = 5` the harmonic n = 6 is missing, without which a flow with n = 2 cannot be nearly incompressible. The mode then grew to 19 J
  instead of a peak of 1.3 J. That minimum is no converged choice: `modes = 10` lowers the peak from 1.31 to 1.13 J.
- The factor of the coupled harmonics sets the memory: 45 GB with 8 rings of degree 3 and `modes = 5`, 49 GB with 9 rings of degree 2 and `modes = 9`.
- The mode should not be resonant with the shape itself. An equilibrium on nested surfaces has a singular current on such a surface, and
  the growth rate then depends on its resolution.
