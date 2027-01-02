title: Temperature and density profiles
---

`profile_transport` computes the steady profiles of electron and ion temperature, and optionally density, that balance
heating, fusion, radiation and transport in a tokamak or stellarator. It prints the errors from the grid, from the inputs and from
the published ranges of the transport coefficients separately
([equations and tests](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md)).

```sh
profile_transport iter.nml
```

The input ([tokamak](https://github.com/itpplasma/milca/blob/main/examples/profile-transport/iter.nml),
[stellarator](https://github.com/itpplasma/milca/blob/main/examples/profile-transport/stellaris.nml),
[beams](https://github.com/itpplasma/milca/blob/main/examples/profile-transport/tftr-beams.nml)) is a namelist `&profiles` in SI units, temperatures
in eV. `rho` is the square root of the normalized toroidal flux.

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file | |
| `major`, `minor`, `elongation`, `field`, `iota` | similar ellipses instead, `iota` as coefficients of powers of `rho**2` | |
| `table` | file with `rho`, dV/drho, the average of \(\lvert\nabla\rho\rvert^2\), minor radius, q, density, heating of electrons and ions, radiation, particle source and, optional, the toroidal rotation in rad/s for the modes, instead | |
| `edge`, `cells` | outermost `rho`, even number of cells | 1, 100 |
| `density` | coefficients of powers of `rho**2` | |
| `solve_density`, `particles`, `width_n` | solve for the density with a source in 1/s. `model%pinch` is \(-RV/D\) | false |
| `power_e`, `power_i`, `width_e`, `width_i` | heating in W, Gaussian in `rho` | 0, 0, 0.4, 0.4 |
| `edge_te`, `edge_ti` | temperatures at `edge` | 100 |
| `boundary_te`, `boundary_ti` | temperatures at `rho` = 1 with `edge` below 1, only for a [steady plasma](../nested-equilibrium.html#steady-plasma) | 100 |
| `centre` | central temperature at the start, selects the burning or the cold state | 5000 |
| `model%zeff`, `model%fuel` | effective charge, 1 for deuterium and tritium | 1, 0 |
| `model%amount`, `model%helium` | amounts of H, D, T and He-3 instead of `model%fuel`, with the D-T, D-D and D-He3 reactions, and helium-4 over \(n_e\) ([equations](https://github.com/itpplasma/milca/blob/main/docs/fuel-mixture.md)) | , 0 |
| `beam_power(1:2)`, `beam_energy`, `beam_isotope`, `beam_width` | neutral beams: power in W that the plasma absorbs, full energy in keV, 'H', 'D' or 'T', Gaussian width in `rho`. Their ions heat the plasma, react with it while they slow down ([equations](https://github.com/itpplasma/milca/blob/main/docs/beam-fusion.md)) and count as particle source with `solve_density`. Need `model%amount` | 0, 0, 'D', 0.4 |
| `beam_shares(1:3, 1:2)` | parts of the power of each beam at the full energy, a half and a third of it | 1, 0, 0 |
| `model%ripple` | effective ripple to the power 3/2, from `wells_eps_eff` | 0 |
| `ripple_shape` | its dependence on the radius: factor on `model%ripple` as coefficients of powers of `rho**2`, all 0 for a uniform ripple | 0 |
| `model%convection` | factor on the heat \(\frac52T\Gamma\) that particles carry, 0 if the diffusivities are effective ones that hold it | 1 |
| `model%limit_reversed` | factor with which negative magnetic shear raises the threshold of the closed ion law, 1 takes the absolute value of the shear | 0 |
| `kinetic_radii` | with `equilibrium`: number of radii at which the drift-kinetic equation gives the collisional heat flux, and with `solve_density` the particle flux, 0 takes closed laws | 0 |
| `neoclassical%...`, `boozer` | its settings as in [`nested_equilibrium`](../nested-equilibrium.html#bootstrap-current), harmonics of the Boozer angles | , 16, 12 |
| `tungsten` | density of tungsten over \(n_e\) at `edge`, which radiates in coronal equilibrium, dilutes the fuel and raises \(Z_{\rm eff}\) ([equations](https://github.com/itpplasma/milca/blob/main/docs/impurity-transport.md)). Its neoclassical flux counts in a tokamak, and in a stellarator with `kinetic_radii`. A stellarator needs `kinetic_radii`, `mode_radii` or `tungsten_diffusion` | 0 |
| `tungsten_diffusion`, `tungsten_speed` | its uniform turbulent diffusivity in m²/s, and its speed in m/s at `rho` = 1, positive outwards and proportional to `rho`. With `mode_radii` the modes give both and these two are ignored | 0, 0 |
| `kinetic_tolerance` | change of the logarithm of T at which the iteration ends | 0.01 |
| `mode_radii`, `mode_tolerance` | number of radii at which linear modes with kinetic electrons give the turbulent fluxes of heat and particles, replaces all turbulent laws. 4 radii take minutes on 14 cores. Change of ln T and ln n at which the iteration ends | 0, 0.005 |
| `mode_beta` | factor on \(\beta\) in the modes, 0 leaves out magnetic fluctuations | 1 |
| `fast_ions`, `fast_mass`, `fast_charge` | table of fast ions as [`neutral_beam`](neutral-beams.md) and [`alpha_orbits`](https://github.com/itpplasma/milca/blob/main/docs/fast-ions.md) write it, their mass in atomic units and charge. They heat, dilute the main ions, press on the surfaces and with `mode_radii` take part in the modes ([equations](https://github.com/itpplasma/milca/blob/main/docs/profile-transport.md#fast-ions)). Needs a given density. The same ions must not enter through `beam_power` or the fusion power as well | , 2, 1 |
| `spread_input` | relative errors of the 24 inputs | see the program |

The turbulence coefficients come from tokamaks. In a stellarator with electron heating use the values of the stellarator example, which follow
measurements in Wendelstein 7-X.
