---
title: Magnetohydrodynamics
ordered_subpage: plasma-bundle.md
                 equilibrium.md
                 stability.md
                 alfven.md
                 response.md
                 nonlinear.md
                 current-diffusion.md
                 disruption-runaways.md
                 vertical-stability.md
                 edge-barrier.md
                 pellet.md
                 profile-transport.md
                 profile-evolution.md
                 density-limit.md
                 electron-cyclotron-heating.md
                 electron-cyclotron-conversion.md
                 electron-cyclotron-start-up.md
                 ion-cyclotron-heating.md
                 neutral-beams.md
                 beam-loads.md
                 neutron-load.md
                 benchmarks.md
                 gaps.md
---

MILCA solves equilibrium, linear and nonlinear problems of
magnetohydrodynamics (MHD). The momentum, induction, Ohm and Ampère equations are

$$
\rho\,(\partial_t v+v\cdot\nabla v)=J\times B-\nabla p,\qquad
\partial_t B=-\nabla\times E,\qquad E+v\times B=\eta J,\qquad
\mu_0J=\nabla\times B,
$$

with mass density \(\rho\), velocity \(v\), current density \(J\), magnetic
field \(B\), pressure \(p\), electric field \(E\) and resistivity \(\eta\).
Ideal MHD has \(\eta=0\). Each page adds the equations for density and pressure.

## Capabilities

1D means a cylinder, 2D an axisymmetric or helically symmetric state, 3D a
stellarator or a perturbed tokamak. *Linear* problems take the equilibrium in
the stated dimension and one family of coupled Fourier harmonics on top.

| Problem | 1D | 2D | 3D |
|---|---|---|---|
| [Equilibrium](equilibrium.html) | force-free pinch | fixed and free boundary | nested surfaces, islands, relaxed regions, free boundary |
| [Linear stability](stability.html) | ideal external and internal modes, wall, vacuum | ideal, fixed boundary | ideal and resistive, fixed or free edge, ideal or resistive wall |
| [Alfvén waves](alfven.html) | continuum | continuum, gap modes, fast-ion drive | continuum, gap modes |
| [Response to external coils](response.html) | layer models | shielded, ideal, resistive | not available |
| [Nonlinear MHD](nonlinear.html) | not available | full visco-resistive MHD, tests only | reduced MHD: tearing modes of tokamaks and stellarators up to saturation, with bootstrap current. Steady states with one island in a circular torus |

The [gaps and bugs](gaps.html) page lists what is missing.

## Programs

| Task | Program | Reads | Page |
|---|---|---|---|
| one plasma in one directory: check, import from and export to IMAS | `milca_bundle` | `bundle.nml`, IMAS, G-EQDSK, VMEC `wout` | [plasma bundle](plasma-bundle.html) |
| tokamak equilibrium, fixed or free boundary | `grad_shafranov_demo`, `gs_spline_fixed`, `gs_free`, `gs_spline_free` | namelist, boundary, coils, profiles | [equilibrium](equilibrium.html) |
| stellarator equilibrium with nested surfaces | `nested_equilibrium` | namelist, or VMEC, GVEC, DESC and SPECTRE input through `milca_import` | [nested equilibrium](../nested-equilibrium.html) |
| equilibrium with islands | `coil_box_vacuum`, `coil_box_equilibrium`, `milca_mrxmhd` | coils, SPECTRE input | [equilibrium](equilibrium.html) |
| kink, tearing and ballooning modes | `mhd_stability` | VMEC `wout` | [stability](stability.html) |
| Alfvén waves and drive by fast ions | `ideal_continuum_vmec`, `ideal_alfven_vmec`, `alfven_continuum`, `alfven_global`, `tae_drive` | VMEC `wout` or Boozer `.bc` | [Alfvén waves](alfven.html) |
| tokamak in the field of external coils | `gs_vacuum_3d`, `gs_response_3d` | G-EQDSK, coils | [response](response.html) |
| width of saturated islands | `island_widths` | namelist, VMEC `wout` | [nonlinear](nonlinear.html) |
| penetration of a fuel pellet and its source of density | `pellet_fuelling` | namelist, VMEC `wout` or G-EQDSK | [fuel pellets](pellet.html) |
| steady profiles of temperature and density | `profile_transport` | namelist with ellipses or a table, VMEC `wout` | [profile transport](profile-transport.html) |
| temperature and density in time | `profile_evolution` | the same and a namelist of the changes | [profiles in time](profile-evolution.html) |
| largest density against radiation | `density_limit` | as `profile_transport` | [density limit](density-limit.html) |
| tearing mode up to saturation | `reduced_tearing` | namelist, VMEC `wout` | [nonlinear](nonlinear.html) |
| current quench of a disruption, runaway electrons | `current_quench` | namelist, VMEC `wout` | [current quench](disruption-runaways.html) |
| load of the first wall by neutrons, damage and lifetime | `neutron_load` | namelist, VMEC `wout` or G-EQDSK, wall | [neutron load](neutron-load.html) |
| vertical instability with wall, coils and control | `vertical_stability` | namelist, VMEC `wout` | [vertical instability](vertical-stability.html) |
| height of the edge barrier of a tokamak | `examples/edge-barrier/height.py` | arguments | [edge barrier](edge-barrier.html) |
| pressure and field around a magnetic island | `island_heat`, `island_pressure` | arguments | [nonlinear](nonlinear.html) |
| heating by electron cyclotron waves | `ec_heating` | namelist, VMEC `wout` | [electron cyclotron heating](electron-cyclotron-heating.html) |
| conversion into Bernstein waves above the cut-off density | `ec_conversion` | namelist | [conversion at the cut-off](electron-cyclotron-conversion.html) |
| start of a plasma with cyclotron waves | `ec_startup` | namelist | [start with cyclotron waves](electron-cyclotron-start-up.html) |
| heating by waves near the gyrofrequencies of the ions | `ion_cyclotron` | namelist, VMEC `wout` or G-EQDSK | [ion cyclotron heating](ion-cyclotron-heating.html) |
| heating, current and torque by neutral beams | `neutral_beam` | namelist, VMEC `wout` | [neutral beams](neutral-beams.html) |
| heat load of beams and lost fast ions on the wall | `wall_heat` | namelist, tables of `neutral_beam` and `alpha_orbits` | [loads of beams](beam-loads.html) |
| vacuum response for JOREK | `jorek_vacuum` | JOREK `boundary.txt` | [nonlinear](nonlinear.html) |

[Benchmarks](benchmarks.html) lists the comparisons with other codes.

## Equilibria and coils of real devices

Equilibria
and coils of real devices come from public sources with an open licence.
[`fetch.py`](https://github.com/itpplasma/milca/tree/main/benchmarks/configurations)
downloads them and checks their checksums.
[Public equilibria and coil sets](https://github.com/itpplasma/milca/blob/main/docs/public-configurations.md)
lists sources and licences.
