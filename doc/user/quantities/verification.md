---
title: Models that check each other
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->

Two models with a common range of validity must agree there within their errors. [Method, limits and gaps](https://github.com/itpplasma/milca/blob/main/docs/verification-chain.md). All differences are relative.

| Colour of the line | Verdict |
|---|---|
| green | verified: difference found and explained difference at most 1 % |
| yellow | accepted: difference inside the explained one, with known cause |
| grey | undecided: explained difference above 1 % without shown cause |
| red | open: difference larger than explained |

Numbers at the lines: largest difference found. Dashed boxes: models without a check.

## Equilibrium

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        exact_equilibrium["exact equilibria: Solov'ev, screw pinch, sheared toroidal states"]
    end
    subgraph principles["first principles"]
        grad_shafranov["Grad-Shafranov equation"]
        nested_map["nested 3D equilibrium"]
        gvec["nested 3D equilibrium of GVEC"]
        relaxed_regions["relaxed regions between ideal interfaces"]
        nonnested["3D equilibrium with islands"]
        resistive_mhd["nonlinear visco-resistive MHD"]
    end
    subgraph reduced["reduced models"]
        shafranov["expansion in the inverse aspect ratio (Shafranov)"]
        fast_isotropic["isotropic pressure \((p_\parallel+p_\perp)/2\) in place of fast ions"]
        island_width["saturated island from the energy of the 3D equilibrium"]
        profile_evolution["profiles of temperature and density in time"]
    end
    exact_equilibrium ---|"5e-6"| grad_shafranov
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    grad_shafranov ---|"2.8 %"| shafranov
    linkStyle 1 stroke:#c99a00,stroke-width:3px
    nested_map ---|"3.3 %"| fast_isotropic
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    exact_equilibrium ---|"2e-5"| nested_map
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    gvec ---|"3e-5"| nested_map
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    grad_shafranov ---|"1.0 %"| resistive_mhd
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    exact_equilibrium ---|"1e-4"| nonnested
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    nested_map ---|"0.2 %"| profile_evolution
    linkStyle 7 stroke:#b5452c,stroke-width:3px
    relaxed_regions ---|"3.0 %"| island_width
    linkStyle 8 stroke:#c99a00,stroke-width:3px
    nested_map ---|"0.1 %"| resistive_mhd
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        exact_equilibrium["exact equilibria: Solov'ev, screw pinch, sheared toroidal states"]
    end
    subgraph principles["first principles"]
        coil_field["vacuum field of coils"]
        nested_map["nested 3D equilibrium"]
        gvec["nested 3D equilibrium of GVEC"]
        relaxed_regions["relaxed regions between ideal interfaces"]
        nonnested["3D equilibrium with islands"]
    end
    subgraph reduced["reduced models"]
        island_width["saturated island from the energy of the 3D equilibrium"]
        profile_evolution["profiles of temperature and density in time"]
    end
    coil_field ---|"1e-4"| relaxed_regions
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    exact_equilibrium ---|"2e-5"| nested_map
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    gvec ---|"3e-5"| nested_map
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    exact_equilibrium ---|"1e-4"| nonnested
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    coil_field ---|"1.0 %"| nonnested
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    nested_map ---|"0.2 %"| profile_evolution
    linkStyle 5 stroke:#b5452c,stroke-width:3px
    relaxed_regions ---|"3.0 %"| island_width
    linkStyle 6 stroke:#c99a00,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| exact equilibria: Solov'ev, screw pinch, sheared toroidal states and Grad-Shafranov equation | poloidal flux | \(a/R_0\) \(0.3\) | 5e-6, verified | 8e-6 | none, equal equations | none | `gs_spline_solovev_rate` |
| Grad-Shafranov equation and expansion in the inverse aspect ratio (Shafranov) | vertical field of a free plasma | \(a/R_0\) \(0.0625\) to \(0.25\) | 2.8 %, accepted | 3.1 % | \((a/R_0)^2\). Cause: falls as the square of the inverse aspect ratio in three steps | current profile | `gs_free_boundary_t5_large_aspect_shafranov` |
| nested 3D equilibrium and isotropic pressure \((p_\parallel+p_\perp)/2\) in place of fast ions | displacement of the magnetic axis by fast ions | \(T_\perp/T_\parallel\) \(0.5\) to \(2\), \(a/R_0\) \(0.05\) to \(0.2\) | 3.3 %, accepted | 3.5 % | \(a/R_0\). Cause: falls with the inverse aspect ratio, 0.6 % at 0.05 | boundary, rotational transform | `fast_pressure_shift` |
| vacuum field of coils and relaxed regions between ideal interfaces | field of the coils inside a surface | \(\beta\) \(0\) | 1e-4, verified | 2e-4 | none, equal equations | none | `mrx_beltrami_qa_biot_savart` |
| exact equilibria: Solov'ev, screw pinch, sheared toroidal states and nested 3D equilibrium | magnetic field with shear and pressure | \(modes\) \(8\) | 2e-5, verified | 2e-5 | none, equal equations | none | `spline_fourier_exact_landreman` `spline_fourier_exact_sheared` `spline_fourier_exact_issan` |
| nested 3D equilibrium of GVEC and nested 3D equilibrium | energy and axis of the equilibrium | \(periods\) \(1\) to \(5\) | 3e-5, verified | 2e-4 | none, equal equations | boundary, profiles, spline space | `spline_fourier_gvec_tokamak` `spline_fourier_gvec_qa` `equilibrium_nested_sf-inverse-vs-gvec-w7x` |
| Grad-Shafranov equation and nonlinear visco-resistive MHD | shift of the axis at rest | \(a/R_0\) \(0.1\) to \(0.33\), \(\beta_p\) \(0.02\) to \(1\) | 1.0 %, verified | 1.0 % | none, equal equations | current profile | `vrmhd_torus_shafranov` |
| exact equilibria: Solov'ev, screw pinch, sheared toroidal states and 3D equilibrium with islands | field and pressure of an axisymmetric state | \(elements\) \(8\) to \(32\) | 1e-4, verified | 2e-4 | none, equal equations | none | `nonnested_coupled_solovev_p2` `nonnested_n0_solovev_p3` |
| vacuum field of coils and 3D equilibrium with islands | width of a vacuum island | \(w/a\) \(0.17\) | 1.0 %, accepted | 1.1 % | none, equal equations. Cause: mesh, largest element 0.2 % of the island at the last refinement | none | `nonnested_vacuum_helical_coil_island` |
| nested 3D equilibrium and profiles of temperature and density in time | temperatures, loop voltage and heat of a steady plasma with its current | \(t/\tau_R\) \(10\) | 0.2 %, open | 0.2 % | \(e^{-t/\tau_R}\). Cause: cells, 3e-4 with 400 of them | fluxes, sources and conductivity | `plasma_evolution_steady` |
| relaxed regions between ideal interfaces and saturated island from the energy of the 3D equilibrium | width of an island | \(w/a\) \(0.2\) | 3.0 %, accepted | 5.0 % | change of the shear across the island, \((w/a)^2\). Cause: change of the shear across the island | outer ideal region | `nested_islands` |
| nested 3D equilibrium and nonlinear visco-resistive MHD | field and current density of an elliptic tokamak | \(\beta\) \(0.01\) | 0.1 %, verified | 0.1 % | none, equal equations | none | `vrmhd_nested_ellipse` |

## Stability

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        ideal_exact["ideal modes of the cylinder: Newcomb, Bessel, Suydam"]
    end
    subgraph principles["first principles"]
        relaxed_regions["relaxed regions between ideal interfaces"]
        ideal_modes["linear ideal MHD in flux coordinates"]
        ideal_tokamak["linear ideal MHD, single toroidal mode"]
        energy_hessian["second variation of the energy of the 3D equilibrium"]
        ideal_response["ideal response to external 3D fields"]
        resistive_mhd["nonlinear visco-resistive MHD"]
    end
    subgraph reduced["reduced models"]
        shafranov["expansion in the inverse aspect ratio (Shafranov)"]
        thin_wall["thin resistive wall around a plasma"]
        filament_circuits["plasma as rigid filaments with circuits"]
    end
    subgraph empirical["empirical laws"]
        pedestal_limit["height and width of the pedestal"]:::lonely
    end
    ideal_exact ---|"5e-4"| relaxed_regions
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"1e-6"| ideal_modes
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.1 %"| ideal_modes
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"6e-4"| ideal_modes
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.6 %"| thin_wall
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.6 %"| ideal_response
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    ideal_modes ---|"2.8 %"| filament_circuits
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    ideal_tokamak ---|"3.5 %"| resistive_mhd
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    ideal_tokamak ---|"2e-6"| energy_hessian
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    ideal_tokamak ---|"1.3 %"| shafranov
    linkStyle 9 stroke:#c99a00,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        ideal_exact["ideal modes of the cylinder: Newcomb, Bessel, Suydam"]
    end
    subgraph principles["first principles"]
        relaxed_regions["relaxed regions between ideal interfaces"]
        ideal_modes["linear ideal MHD in flux coordinates"]
        energy_hessian["second variation of the energy of the 3D equilibrium"]
        ideal_response["ideal response to external 3D fields"]
    end
    subgraph reduced["reduced models"]
        thin_wall["thin resistive wall around a plasma"]
    end
    ideal_exact ---|"5e-4"| relaxed_regions
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"1e-6"| ideal_modes
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.1 %"| ideal_modes
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.6 %"| thin_wall
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    ideal_exact ---|"0.6 %"| ideal_response
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    ideal_modes ---|"0.9 %"| energy_hessian
    linkStyle 5 stroke:#888888,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and relaxed regions between ideal interfaces | second variation of the energy | \(a/R_0\) \(0.05\) to \(0.1\) | 5e-4, verified | 0.2 % | \((a/R_0)^2\) | none | `mrx_stability` |
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and linear ideal MHD in flux coordinates | growth rate of kinks, continuum, ballooning | \(m\) \(0\) to \(3\) | 1e-6, verified | 1e-6 | none, equal equations | none | `ideal_flux_kink` `ideal_flux_ballooning` `ideal_cylinder_bounds` `ideal_flux_continuum` |
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and linear ideal MHD in flux coordinates | frequencies and growth rates of a uniform plasma near the firehose and mirror limits | \(a/R_0\) \(2.30\cdot10^{-3}\) to \(9.40\cdot10^{-3}\) | 0.1 %, verified | 0.2 % | \(a/R_0\), extrapolated | pressure \(p_\parallel(B)\) of the species | `map_spectrum_limits` |
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and linear ideal MHD in flux coordinates | vertical growth rate of a solved ellipse and its derivatives | \(a/R_0\) \(0.025\) to \(0.05\) | 6e-4, verified | 0.2 % | \((a/R_0)^2\), extrapolated | none | `state_stability_vertical` |
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and thin resistive wall around a plasma | growth rate with a resistive wall | \(a/R_0\) \(0.025\) to \(0.05\), \(\tau_w/\tau_A\) \(1\) to \(1.00\cdot10^{4}\) | 0.6 %, verified | 0.7 % | \((a/R_0)^2\), extrapolated | wall as a thin sheet | `resistive_wall_kink` `resistive_wall_shell` |
| ideal modes of the cylinder: Newcomb, Bessel, Suydam and ideal response to external 3D fields | perturbed field over the radius with pressure and current | \(a/R_0\) \(0.025\) to \(0.1\), \(\beta\) \(0\) to \(0.5\) | 0.6 %, verified | 0.8 % | \((a/R_0)^2\) | none | `mhd_newcomb_screw_pinch_limit` |
| linear ideal MHD in flux coordinates and plasma as rigid filaments with circuits | growth rate of the vertical mode with a wall | \(a/R_0\) \(0.05\) to \(0.25\) | 2.8 %, accepted | 3.1 % | \((a/R_0)^2\). Cause: falls to 0.1 % at an aspect ratio of 20 | uniform current density | `vertical_stability_circuits` `vertical_circuits_ellipse` |
| linear ideal MHD, single toroidal mode and nonlinear visco-resistive MHD | growth rate of a resistive tearing mode | \(a/R_0\) \(0.1\), \(S\) \(3.30\cdot10^{4}\) | 3.5 %, accepted | 3.7 % | none, equal equations. Cause: 8 rings of elements in the test, 0.06 % on 12 | none | `toroidal_evolution_linear` |
| linear ideal MHD, single toroidal mode and second variation of the energy of the 3D equilibrium | lowest eigenvalue of the energy of a torus | \(elements\) \(12\) | 2e-6, verified | 4e-5 | none, equal equations | same equilibrium | `map_spectrum_torus` |
| linear ideal MHD in flux coordinates and second variation of the energy of the 3D equilibrium | energy of the lowest perturbation | \(m\) \(10\) | 0.9 %, undecided | 22 % | none, equal equations | same equilibrium | `map_spectrum_qa` |
| linear ideal MHD, single toroidal mode and expansion in the inverse aspect ratio (Shafranov) | Mercier criterion of a circular tokamak | \(a/R_0\) \(0.05\) to \(0.1\) | 1.3 %, accepted | 1.3 % | \((a/R_0)^2\), from the value at half the ratio. Cause: falls by 4 when the inverse aspect ratio is halved | none | `ideal_flux_tokamak_mercier` |

## Islands and nonlinear magnetohydrodynamics

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        tearing_exact["tearing index of the cylinder"]
    end
    subgraph principles["first principles"]
        ideal_response["ideal response to external 3D fields"]
        resistive_mhd["nonlinear visco-resistive MHD"]
        kinetic_layer["kinetic resonant layer"]
        island_kinetics["drift kinetics across an island"]
    end
    subgraph reduced["reduced models"]
        reduced_mhd["reduced MHD"]
        island_width["saturated island from the energy of the 3D equilibrium"]
        reconnection_range["range of reconnected fluxes"]
    end
    tearing_exact ---|"0.8 %"| ideal_response
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    tearing_exact ---|"10e-4"| reduced_mhd
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    resistive_mhd ---|"1.6 %"| reduced_mhd
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    resistive_mhd ---|"4.9 %"| reduced_mhd
    linkStyle 3 stroke:#c99a00,stroke-width:3px
    tearing_exact ---|"0.9 %"| island_width
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    reduced_mhd ---|"15 %"| island_width
    linkStyle 5 stroke:#888888,stroke-width:3px
    tearing_exact ---|"0.3 %"| kinetic_layer
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    island_kinetics ---|"4.5 %"| island_width
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    kinetic_layer ---|"1e-5"| reconnection_range
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    resistive_mhd ---|"1e-4"| reduced_mhd
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| tearing index of the cylinder and ideal response to external 3D fields | tearing index from the ideal response | \(a/R_0\) \(0.025\) | 0.8 %, verified | 1.0 % | \((a/R_0)^2\) | none | `mhd_closure_tearing_delta_prime` |
| tearing index of the cylinder and reduced MHD | growth rate of a tearing mode | \(a/R_0\) \(0.025\) | 10e-4, verified | 0.1 % | none, equal equations | ordering of reduced MHD | `reduced_mhd_tearing_growth` `reduced_mhd_tearing_neoclassical` |
| nonlinear visco-resistive MHD and reduced MHD | growth rate of a tearing mode | \(a/R_0\) \(0.1\), \(S\) \(1000\) to \(3.30\cdot10^{4}\) | 1.6 %, accepted | 2.7 % | \((a/R_0)^2\). Cause: 1.6 % from 8 rings of elements, 0.6 % remain on 16 | isothermal closure | `helical_evolution_linear` `vrmhd_cylinder_linear` |
| nonlinear visco-resistive MHD and reduced MHD | magnetic energy of the saturated island | \(a/R_0\) \(0.1\), \(S\) \(3.30\cdot10^{4}\) | 4.9 %, accepted | 5.1 % | \((a/R_0)^2\). Cause: coarse elements of the test | isothermal closure | `helical_evolution_saturation` |
| tearing index of the cylinder and saturated island from the energy of the 3D equilibrium | energy of a small island, tearing index | \(w/a\) \(0.02\) to \(0.04\) | 0.9 %, accepted | 1.2 % | width of the relaxed shell, extrapolated. Cause: falls with the width of the shell | none | `island_width` `relaxed_layer_current` |
| reduced MHD and saturated island from the energy of the 3D equilibrium | width of an island driven by bootstrap current | \(w/a\) \(0.04\) to \(0.1\) | 15 %, undecided | 16 % | pressure profile inside of the island | fitted bootstrap current | `island_width` |
| tearing index of the cylinder and kinetic resonant layer | shielded field of an ideal plasma | \(\delta/r_s\) \(1.00\cdot10^{-3}\) to \(0.01\) | 0.3 %, verified | 0.4 % | width of the layer | none | `kinetic_layer_cylinder` `kinetic_layer_match` |
| drift kinetics across an island and saturated island from the energy of the 3D equilibrium | bootstrap current lost in an island | \(\rho_\theta/w\) \(0.02\) | 4.5 %, accepted | 6.5 % | layer at the separatrix as wide as the ion orbits. Cause: falls from 14 % to 3 % while the orbits narrow from 0.1 to 0.01 half-widths | none | `dk_island_wide` |
| kinetic resonant layer and range of reconnected fluxes | reconnected flux of three coupled surfaces | \(surfaces\) \(1\) to \(3\) | 1e-5, verified | 1e-5 | the range contains every layer | outer ideal region | `resonance_range` |
| nonlinear visco-resistive MHD and reduced MHD | pressure change with sound waves and a source | \(S_0\) \(0.01\) to \(0.04\) | 1e-4, verified | 1e-4 | compression, order S_0 | none | `reduced_mhd_low_beta_limit` |

## Collisional transport and orbits

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        collision_limits["collision integrals of Maxwellians, plasma dispersion"]
        neoclassical_limits["banana, plateau and collisional limits"]
    end
    subgraph principles["first principles"]
        island_kinetics["drift kinetics across an island"]
        collision_operator["Coulomb collision operator"]
        drift_kinetics_3d["drift kinetics in two angles"]
        drift_kinetics_2d["drift kinetics in one angle"]
        drift_kinetics_hp["drift kinetics with adaptive elements"]
        orbit_monte_carlo["orbits with collisions from the axis to the wall"]
        ntv_finite_orbits["torque of 3D fields with orbits of finite width"]
        runaway_kinetics["relativistic kinetic equation of electrons"]
    end
    subgraph reduced["reduced models"]
        drift_kinetics_moments["drift kinetics with moments of the collisions, impurities"]
        monoenergetic["drift kinetics at one energy"]
        ntv_thin_orbits["torque of 3D fields on thin orbits"]
        cyclotron_current["current driven by electron cyclotron waves"]
        transport_3d["fluid transport in 3D from the axis to the wall"]
        profile_solver["steady profiles of temperature and density"]
    end
    subgraph empirical["empirical laws"]
        fitted_neoclassical["fitted bootstrap current and conductivity"]
        closed_neoclassical["collisional laws of the profile solver"]
    end
    monoenergetic ---|"3e-5"| island_kinetics
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    collision_limits ---|"3e-11"| collision_operator
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    neoclassical_limits ---|"5e-6"| monoenergetic
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    orbit_monte_carlo ---|"0.6 %"| monoenergetic
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    orbit_monte_carlo ---|"0.5 %"| drift_kinetics_moments
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    monoenergetic ---|"2e-14"| drift_kinetics_2d
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    monoenergetic ---|"3e-9"| drift_kinetics_hp
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    drift_kinetics_2d ---|"1.0 %"| fitted_neoclassical
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    drift_kinetics_2d ---|"8.9 %"| fitted_neoclassical
    linkStyle 8 stroke:#b5452c,stroke-width:3px
    drift_kinetics_2d ---|"11 %"| fitted_neoclassical
    linkStyle 9 stroke:#888888,stroke-width:3px
    drift_kinetics_2d ---|"2.7 %"| fitted_neoclassical
    linkStyle 10 stroke:#b5452c,stroke-width:3px
    neoclassical_limits ---|"1.1 %"| drift_kinetics_moments
    linkStyle 11 stroke:#888888,stroke-width:3px
    drift_kinetics_3d ---|"3.7 %"| drift_kinetics_moments
    linkStyle 12 stroke:#b5452c,stroke-width:3px
    neoclassical_limits ---|"1.5 %"| closed_neoclassical
    linkStyle 13 stroke:#c99a00,stroke-width:3px
    ntv_finite_orbits ---|"1e-7"| ntv_thin_orbits
    linkStyle 14 stroke:#2e7d4f,stroke-width:3px
    ntv_thin_orbits ---|"2e-11"| drift_kinetics_2d
    linkStyle 15 stroke:#2e7d4f,stroke-width:3px
    collision_limits ---|"2e-4"| profile_solver
    linkStyle 16 stroke:#2e7d4f,stroke-width:3px
    drift_kinetics_3d ---|"1e-13"| drift_kinetics_2d
    linkStyle 17 stroke:#2e7d4f,stroke-width:3px
    drift_kinetics_2d ---|"14 %"| closed_neoclassical
    linkStyle 18 stroke:#b5452c,stroke-width:3px
    orbit_monte_carlo ---|"1.6 %"| transport_3d
    linkStyle 19 stroke:#888888,stroke-width:3px
    orbit_monte_carlo ---|"13 %"| transport_3d
    linkStyle 20 stroke:#c99a00,stroke-width:3px
    orbit_monte_carlo ---|"0.3 %"| transport_3d
    linkStyle 21 stroke:#2e7d4f,stroke-width:3px
    collision_operator ---|"2.8 %"| runaway_kinetics
    linkStyle 22 stroke:#c99a00,stroke-width:3px
    collision_operator ---|"1.0 %"| drift_kinetics_2d
    linkStyle 23 stroke:#c99a00,stroke-width:3px
    collision_operator ---|"20 %"| fitted_neoclassical
    linkStyle 24 stroke:#b5452c,stroke-width:3px
    collision_operator ---|"0.1 %"| cyclotron_current
    linkStyle 25 stroke:#2e7d4f,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        collision_limits["collision integrals of Maxwellians, plasma dispersion"]
    end
    subgraph principles["first principles"]
        collision_operator["Coulomb collision operator"]
        drift_kinetics_3d["drift kinetics in two angles"]
        drift_kinetics_2d["drift kinetics in one angle"]
        orbit_monte_carlo["orbits with collisions from the axis to the wall"]
        runaway_kinetics["relativistic kinetic equation of electrons"]
    end
    subgraph reduced["reduced models"]
        drift_kinetics_moments["drift kinetics with moments of the collisions, impurities"]
        monoenergetic["drift kinetics at one energy"]
        wells["trapped particles in the wells of a field line"]
        ntv_thin_orbits["torque of 3D fields on thin orbits"]
        cyclotron_current["current driven by electron cyclotron waves"]
        transport_3d["fluid transport in 3D from the axis to the wall"]
        profile_solver["steady profiles of temperature and density"]
    end
    subgraph empirical["empirical laws"]
        fitted_neoclassical["fitted bootstrap current and conductivity"]
        closed_neoclassical["collisional laws of the profile solver"]
    end
    collision_limits ---|"3e-11"| collision_operator
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    monoenergetic ---|"2e-14"| drift_kinetics_2d
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    monoenergetic ---|"7.0 %"| wells
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    drift_kinetics_2d ---|"1.0 %"| fitted_neoclassical
    linkStyle 3 stroke:#c99a00,stroke-width:3px
    drift_kinetics_2d ---|"8.9 %"| fitted_neoclassical
    linkStyle 4 stroke:#b5452c,stroke-width:3px
    drift_kinetics_2d ---|"2.7 %"| fitted_neoclassical
    linkStyle 5 stroke:#b5452c,stroke-width:3px
    drift_kinetics_3d ---|"3.7 %"| drift_kinetics_moments
    linkStyle 6 stroke:#b5452c,stroke-width:3px
    ntv_thin_orbits ---|"2e-11"| drift_kinetics_2d
    linkStyle 7 stroke:#2e7d4f,stroke-width:3px
    collision_limits ---|"2e-4"| profile_solver
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    drift_kinetics_3d ---|"1e-13"| drift_kinetics_2d
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
    drift_kinetics_3d ---|"22 %"| closed_neoclassical
    linkStyle 10 stroke:#888888,stroke-width:3px
    orbit_monte_carlo ---|"1.6 %"| transport_3d
    linkStyle 11 stroke:#888888,stroke-width:3px
    orbit_monte_carlo ---|"13 %"| transport_3d
    linkStyle 12 stroke:#c99a00,stroke-width:3px
    orbit_monte_carlo ---|"0.3 %"| transport_3d
    linkStyle 13 stroke:#2e7d4f,stroke-width:3px
    collision_operator ---|"2.8 %"| runaway_kinetics
    linkStyle 14 stroke:#c99a00,stroke-width:3px
    collision_operator ---|"20 %"| fitted_neoclassical
    linkStyle 15 stroke:#b5452c,stroke-width:3px
    collision_operator ---|"0.1 %"| cyclotron_current
    linkStyle 16 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| drift kinetics at one energy and drift kinetics across an island | bootstrap coefficient without an island | \(\epsilon\) \(0.1\) | 3e-5, verified | 1e-4 | none, equal equations | pitch-angle scattering | `dk_island_frozen` |
| collision integrals of Maxwellians, plasma dispersion and Coulomb collision operator | collision rates, friction, heat exchange | \(T_i/T_e\) \(0.7\) to \(1\) | 3e-11, verified | 1e-10 | none, equal equations | Coulomb logarithm | `dk_collop_rates` `dk_collop_exchange_pair` `dk_collop_fp_moments` |
| banana, plateau and collisional limits and drift kinetics at one energy | radial diffusion and bootstrap coefficient | \(\nu_*\) \(1.00\cdot10^{-6}\) to \(1000\) | 5e-6, verified | 1e-5 | next order in the collision frequency | none | `dk_mono_banana` `dk_mono_plateau` `dk_mono_pfirsch_schlueter` `dk_mono_collisionless` |
| orbits with collisions from the axis to the wall and drift kinetics at one energy | radial diffusion | \(\nu q R/v\) \(0.02\) to \(2\) | 0.6 %, verified | 0.8 % | none, equal equations. Cause: statistical error of the markers | none | `plasma_mc_banana` `plasma_mc_plateau` `plasma_mc_collisional` |
| orbits with collisions from the axis to the wall and drift kinetics with moments of the collisions, impurities | radial diffusion of a trace of carbon in deuterium | \(\nu q R/v\) \(0.04\) to \(0.64\) | 0.5 %, accepted | 1.3 % | none, equal equations. Cause: statistical error of the markers | Coulomb logarithm, friction on electrons added to the second | `plasma_mc_carbon` `plasma_mc_hot_carbon` |
| drift kinetics at one energy and drift kinetics in one angle | coefficients of a quasi-helical field | \(\nu_*\) \(0.01\) to \(1\) | 2e-14, verified | 1e-10 | none, equal equations | Legendre polynomials | `dk_mono_quasisymmetric_3d` `ntv_surface_monoenergetic` |
| drift kinetics at one energy and drift kinetics with adaptive elements | radial diffusion, bootstrap, conductivity | \(\nu_*\) \(1.00\cdot10^{-3}\) to \(1\) | 3e-9, verified | 6e-9 | none, equal equations | pitch-angle scattering | `dk_hp_reference` |
| drift kinetics at one energy and trapped particles in the wells of a field line | diffusion of ripple-trapped particles, effective ripple | \(\nu R/v\) \(6.00\cdot10^{-5}\) to \(2.50\cdot10^{-4}\), \(\epsilon_h\) \(0.05\) to \(0.1\) | 7.0 %, accepted | 11 % | layer at the trapping boundary, \(\sqrt\nu\). Cause: the excess halves when the collision frequency falls by 4 | none | `model_pairs_ripple` |
| drift kinetics in one angle and fitted bootstrap current and conductivity | bootstrap current | \(\nu_{*e}\) \(0.065\) to \(0.35\), \(\epsilon\) \(0.15\) | 1.0 %, accepted | 8.9 % | fit error against SFINCS. Cause: fit of one trapped fraction | Coulomb logarithm | `model_pairs_current` `neoclassical_chart_symmetry` `bootstrap_current_published` |
| drift kinetics in one angle and fitted bootstrap current and conductivity | bootstrap current of a collisional plasma | \(\nu_{*e}\) \(1.85\), \(\epsilon\) \(0.15\) | 8.9 %, open | 8.4 % | fit error against SFINCS | Coulomb logarithm | `model_pairs_current` |
| drift kinetics in one angle and fitted bootstrap current and conductivity | bootstrap current of deuterium with carbon | \(Z_{\rm eff}\) \(2.5\), \(\nu_{*e}\) \(0.49\), \(\epsilon\) \(0.1\) | 11 %, undecided | 11 % | fit error stated by its authors | Coulomb logarithm | `neoclassical_chart_ions` |
| drift kinetics in one angle and fitted bootstrap current and conductivity | parallel conductivity | \(\nu_{*e}\) \(0.065\) to \(1.85\), \(\epsilon\) \(0.15\) | 2.7 %, open | 0.5 % | error of the fit, not given | Coulomb logarithm | `model_pairs_current` |
| banana, plateau and collisional limits and drift kinetics with moments of the collisions, impurities | diffusivity and speed of collisional tungsten | \(m_i/m_z\) \(0.011\) | 1.1 %, undecided | 1.2 % | mass ratio \(m_i/m_z\) | Coulomb logarithm | `dk_moment_friction` |
| drift kinetics in two angles and drift kinetics with moments of the collisions, impurities | flux of ions and tungsten by the gradients of the ions | \(\epsilon_h\) \(0\) to \(0.04\) | 3.7 %, open | 1.1 % | field particles in Legendre degrees above 1, size not estimated. Cause: pitch-angle scattering alone in Legendre degrees above 1 | collision operator | `dk_moment_kinetic` `impurity_transport_operators` |
| banana, plateau and collisional limits and collisional laws of the profile solver | ion heat conductivity | \(\epsilon\) \(0.02\) | 1.5 %, accepted | 2.1 % | finite collisionality. Cause: interpolation between both limits | none | `profile_transport_neoclassical` |
| torque of 3D fields with orbits of finite width and torque of 3D fields on thin orbits | torque of a non-axisymmetric field | \(\rho_\theta/a\) \(1.00\cdot10^{-4}\) to \(1.00\cdot10^{-3}\) | 1e-7, verified | 1e-6 | orbit width | plasma response as input | `ntv_orbit_geometry_thin` |
| torque of 3D fields on thin orbits and drift kinetics in one angle | fluxes and torque | \(\nu_*\) \(0.01\) to \(1\) | 2e-11, verified | 2e-10 | none, equal equations | collision operator | `ntv_surface_quasisymmetric` `ntv_surface_axisymmetric` |
| collision integrals of Maxwellians, plasma dispersion and steady profiles of temperature and density | heat exchange of electrons and ions | \(T_i/T_e\) \(0.5\) to \(1\) | 2e-4, verified | 0.1 % | none, equal equations | Coulomb logarithm | `profile_transport_exchange` |
| drift kinetics in two angles and drift kinetics in one angle | bootstrap current and radial fluxes | \(eaE_r/T\) \(0\) | 1e-13, verified | 2e-9 | none, equal equations | Legendre polynomials, collision operator | `neoclassical_chart_symmetry` |
| drift kinetics in one angle and collisional laws of the profile solver | heat diffusivity of ions | \(n_e [m^{-3}]\) \(2.00\cdot10^{18}\) to \(2.00\cdot10^{21}\), \(\epsilon\) \(0.12\) | 14 %, open | 1.0 % | error of the fit, not given. Cause: fit of Chang and Hinton, low at high collision frequency | Coulomb logarithm | `profile_transport_kinetic_tokamak` |
| drift kinetics in two angles and collisional laws of the profile solver | heat diffusivities of electrons and ions | \(\epsilon_{eff}\) \(0.084\) | 22 %, undecided | 34 % | error of the interpolation, not given | Coulomb logarithm | `profile_transport_kinetic_stellarator` |
| orbits with collisions from the axis to the wall and fluid transport in 3D from the axis to the wall | particles inside and outside of an X point | \(\lambda/L\) \(0.02\) | 1.6 %, undecided | 3.1 % | \((\lambda/L)\) beyond the jump of the density at the wall | field, diffusion along the field from drift kinetics | `edge_orbit_diffusion_orbits` |
| orbits with collisions from the axis to the wall and fluid transport in 3D from the axis to the wall | mean depth of recycled atoms in front of a wall | \(T [eV]\) \(2\) to \(100\) | 13 %, accepted | 43 % | \(\lambda/L\), flux limit 0.7. Cause: atoms cross the plasma within a mean free path | rate coefficients | `heat_3d_atoms_kinetic` |
| orbits with collisions from the axis to the wall and fluid transport in 3D from the axis to the wall | density between axis and wall in a field with a 2/1 island | \(D_\parallel/D_\perp\) \(1.00\cdot10^{5}\) | 0.3 %, verified | 0.3 % | none, equal equations. Cause: statistical error of the particles | field | `heat_3d_walk` |
| Coulomb collision operator and relativistic kinetic equation of electrons | conductivity with trapped electrons, momentum returned in all degrees | \(f_t\) \(0.25\) to \(0.75\) | 2.8 %, accepted | 2.8 % | momentum returned in the degrees 3, 5, .... Cause: the first model keeps degree 1 | none | `model_pairs_resistance` |
| Coulomb collision operator and drift kinetics in one angle | conductivity with trapped electrons | \(\nu_{*e}\) \(0\), \(\epsilon\) \(0.3\) | 1.0 %, accepted | 2.0 % | none, equal equations. Cause: extrapolation to vanishing collisions | collision operator | `model_pairs_resistance` |
| Coulomb collision operator and fitted bootstrap current and conductivity | conductivity without collisions of trapped electrons | \(f_t\) \(0.25\) to \(0.75\) | 20 %, open | 1e-5 | error of the fit, not given | none | `model_pairs_resistance` |
| Coulomb collision operator and current driven by electron cyclotron waves | conductivity with trapped electrons | \(f_t\) \(0.25\) to \(0.75\) | 0.1 %, verified | 0.1 % | none, equal equations. Cause: Legendre degrees above 5 | no collisions during a bounce | `model_pairs_resistance` |

## Turbulence and confinement

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        dispersion_relation["dispersion relation of the uniform slab"]
    end
    subgraph principles["first principles"]
        gyrokinetics["gyrokinetics of a flux tube"]
        gyrokinetic_markers["gyrokinetics with markers"]
    end
    subgraph reduced["reduced models"]
        drift_fluid["drift waves in a fluid (Hasegawa-Wakatani)"]
        drift_alfven_fluid["electromagnetic drift waves in a fluid"]
        quasilinear["quasilinear and gyrofluid fluxes"]
        profile_solver["steady profiles of temperature and density"]
    end
    subgraph empirical["empirical laws"]
        critical_gradient["critical gradient from averages along field lines"]
        critical_gradient_tokamak["critical gradient of circular tokamaks"]
        confinement_law["scaling laws of the energy confinement"]
        confinement_posterior["posterior of scaling laws over classes and devices"]
    end
    dispersion_relation ---|"0.2 %"| gyrokinetics
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"0.5 %"| gyrokinetic_markers
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    critical_gradient ---|"0.2 %"| critical_gradient_tokamak
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"3e-14"| drift_fluid
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    drift_fluid ---|"8e-9"| drift_alfven_fluid
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    confinement_posterior ---|"2e-9"| confinement_law
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    confinement_posterior ---|"0.1 %"| confinement_law
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    gyrokinetics ---|"0.4 %"| quasilinear
    linkStyle 7 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.1 %"| quasilinear
    linkStyle 8 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.7 %"| quasilinear
    linkStyle 9 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.3 %"| quasilinear
    linkStyle 10 stroke:#888888,stroke-width:3px
    dispersion_relation ---|"8e-4"| quasilinear
    linkStyle 11 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"2e-4"| quasilinear
    linkStyle 12 stroke:#2e7d4f,stroke-width:3px
    quasilinear ---|"1e-5"| profile_solver
    linkStyle 13 stroke:#2e7d4f,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        dispersion_relation["dispersion relation of the uniform slab"]
    end
    subgraph principles["first principles"]
        gyrokinetics["gyrokinetics of a flux tube"]
        gyrokinetic_markers["gyrokinetics with markers"]
    end
    subgraph reduced["reduced models"]
        drift_fluid["drift waves in a fluid (Hasegawa-Wakatani)"]
        drift_alfven_fluid["electromagnetic drift waves in a fluid"]
        quasilinear["quasilinear and gyrofluid fluxes"]
        profile_solver["steady profiles of temperature and density"]
    end
    subgraph empirical["empirical laws"]
        confinement_law["scaling laws of the energy confinement"]
        confinement_posterior["posterior of scaling laws over classes and devices"]
    end
    dispersion_relation ---|"0.2 %"| gyrokinetics
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"0.5 %"| gyrokinetic_markers
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"3e-14"| drift_fluid
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    drift_fluid ---|"8e-9"| drift_alfven_fluid
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    confinement_posterior ---|"2e-9"| confinement_law
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    confinement_posterior ---|"0.1 %"| confinement_law
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    gyrokinetics ---|"0.4 %"| quasilinear
    linkStyle 6 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.1 %"| quasilinear
    linkStyle 7 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.7 %"| quasilinear
    linkStyle 8 stroke:#888888,stroke-width:3px
    gyrokinetics ---|"0.3 %"| quasilinear
    linkStyle 9 stroke:#888888,stroke-width:3px
    dispersion_relation ---|"8e-4"| quasilinear
    linkStyle 10 stroke:#2e7d4f,stroke-width:3px
    dispersion_relation ---|"2e-4"| quasilinear
    linkStyle 11 stroke:#2e7d4f,stroke-width:3px
    quasilinear ---|"1e-5"| profile_solver
    linkStyle 12 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| dispersion relation of the uniform slab and gyrokinetics of a flux tube | frequency and growth of ion modes in a slab | \(k_\perp\rho_i\) \(0.3\) | 0.2 %, verified | 0.3 % | none, equal equations | adiabatic electrons | `gk_tube_slab` `gk_tube_eigen` `gk_tube_moments` `gk_slab_itg` |
| dispersion relation of the uniform slab and gyrokinetics with markers | frequency and growth of ion modes in a slab | \(k_\perp\rho_i\) \(0.3\) | 0.5 %, verified | 1.0 % | none, equal equations | adiabatic electrons | `gk_slab_pic_itg` |
| critical gradient from averages along field lines and critical gradient of circular tokamaks | threshold and stiffness of ion and electron modes | \(a/R_0\) \(0.01\) to \(0.03\) | 0.2 %, verified | 0.3 % | shape of the surfaces, \(a/R_0\) | fit to published gyrokinetic runs | `itg_lines_circular` `itg_lines_faces` `itg_lines_fluxes` |
| dispersion relation of the uniform slab and drift waves in a fluid (Hasegawa-Wakatani) | frequency and growth of drift waves | \(k_y\rho_s\) \(0.1\) to \(2\) | 3e-14, verified | 1e-13 | none, equal equations | fluid equations | `hasegawa_wakatani_oracles` `drift_dispersion_fluid_roots` |
| drift waves in a fluid (Hasegawa-Wakatani) and electromagnetic drift waves in a fluid | growth of drift waves without induction | \(\beta m_i/m_e\) \(1.00\cdot10^{-9}\) to \(1.00\cdot10^{-8}\) | 8e-9, verified | 1e-8 | induction and inertia of electrons | cold ions | `drift_dispersion_fluid_roots` `drift_alfven_oracles` |
| posterior of scaling laws over classes and devices and scaling laws of the energy confinement | exponents at the maximum of the restricted likelihood | \(1/\text{width of the priors}\) \(1.00\cdot10^{-6}\) to \(1.00\cdot10^{-4}\) | 2e-9, verified | 1e-8 | priors | mean of the inputs of a device | `fortinfer/hierarchy` |
| posterior of scaling laws over classes and devices and scaling laws of the energy confinement | exponent between devices minus that inside them | \(\text{devices}\) \(12\) | 0.1 %, verified | 0.6 % | none, equal equations | equal rows per device | `scaling_diagnosis` |
| gyrokinetics of a flux tube and quasilinear and gyrofluid fluxes | linear growth rate and frequency of the Cyclone case | \(k_y\rho_i\) \(0.2\) to \(0.5\) | 0.4 %, undecided | 1.5 % | none, equal equations | geometry file, adiabatic electrons | `gk_line` `gk_tube_growth` |
| gyrokinetics of a flux tube and quasilinear and gyrofluid fluxes | quasilinear weight of the ion heat flux, Cyclone case | \(k_y\rho_i\) \(0.3\) | 0.1 %, undecided | 3.0 % | none, equal equations | adiabatic electrons | `gk_tube_growth` |
| gyrokinetics of a flux tube and quasilinear and gyrofluid fluxes | frequency and growth with kinetic electrons and magnetic fluctuations, Cyclone case | \(\beta\) \(0\) to \(0.015\) | 0.7 %, undecided | 1.1 % | none, equal equations | geometry file, mass ratio of 1/25 | `gk_tube_species` |
| gyrokinetics of a flux tube and quasilinear and gyrofluid fluxes | frequency and growth with kinetic electrons, magnetic fluctuations and fast helium 3, Cyclone case | \(\beta\) \(2.00\cdot10^{-3}\) | 0.3 %, undecided | 1.1 % | none, equal equations | geometry file, mass ratio of 1/25 | `gk_tube_species` |
| dispersion relation of the uniform slab and quasilinear and gyrofluid fluxes | density response of fast Maxwellian ions in resonance with their drift | \(T_f/T_e\) \(20\) | 8e-4, verified | 0.1 % | none, equal equations | uniform field and potential | `gk_line` |
| dispersion relation of the uniform slab and quasilinear and gyrofluid fluxes | density response of slowing-down ions on straight orbits | \(E_b/T_e\) \(30\) | 2e-4, verified | 0.1 % | none, equal equations | uniform field without drift | `gk_line` |
| quasilinear and gyrofluid fluxes and steady profiles of temperature and density | turbulent particle flux of a trace of the main ions and of the electrons | \(r/a\) \(0.5\) | 1e-5, verified | 1e-5 | none, equal equations | linear modes and their amplitude | `impurity_transport_turbulence` `gk_turbulent_flux` |

## Waves

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        alfven_cylinder["Alfven continuum of the cylinder"]
        cyclotron_exact["rays in a slab, absorption of a cold plasma"]
        ion_cyclotron_exact["tunnelling of the fast wave, response of a hot plasma from the orbits"]
    end
    subgraph principles["first principles"]
        alfven_modes["Alfven modes of the 3D equilibrium"]
        alfven_drive["power of fast ions in an Alfven mode from orbit harmonics"]
        alfven_markers["power of fast ions in an Alfven mode from markers"]
        cyclotron_layer["full waves in a layered cold plasma"]
        cyclotron_layer_warm["full waves in a layered warm plasma with the Bernstein wave"]
        electron_orbit["relativistic orbit of an electron in a beam of waves"]
        ion_cyclotron_waves["full waves near the gyrofrequencies of the ions"]
        hot_dielectric["dielectric tensor from the distribution function"]
        ion_cyclotron_tail["Fokker-Planck equation of ions heated by ion cyclotron waves"]
    end
    subgraph reduced["reduced models"]
        cyclotron_rays["rays of electron cyclotron waves"]
        cyclotron_passes["rays over several passes with reflection at the wall"]
        cyclotron_background["isotropic background of cyclotron waves"]
        bernstein_rays["rays and absorption of the electron Bernstein wave"]
        conversion_formula["conversion at the cut-off for a long gradient"]
        electron_capture["energy of captured electrons at the breakdown"]
    end
    alfven_cylinder ---|"0.1 %"| alfven_modes
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    alfven_drive ---|"0.6 %"| alfven_markers
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    cyclotron_exact ---|"1.0 %"| cyclotron_rays
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    hot_dielectric ---|"1.0 %"| cyclotron_rays
    linkStyle 3 stroke:#c99a00,stroke-width:3px
    hot_dielectric ---|"9.6 %"| cyclotron_rays
    linkStyle 4 stroke:#b5452c,stroke-width:3px
    cyclotron_exact ---|"3e-7"| cyclotron_passes
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    cyclotron_passes ---|"0.8 %"| cyclotron_background
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    cyclotron_exact ---|"0.6 %"| cyclotron_layer
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    cyclotron_exact ---|"0.1 %"| cyclotron_layer
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    cyclotron_layer ---|"0.9 %"| conversion_formula
    linkStyle 9 stroke:#c99a00,stroke-width:3px
    cyclotron_layer ---|"0.3 %"| cyclotron_layer_warm
    linkStyle 10 stroke:#2e7d4f,stroke-width:3px
    hot_dielectric ---|"7e-13"| bernstein_rays
    linkStyle 11 stroke:#2e7d4f,stroke-width:3px
    cyclotron_layer_warm ---|"4.4 %"| bernstein_rays
    linkStyle 12 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_exact ---|"2.9 %"| ion_cyclotron_waves
    linkStyle 13 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_exact ---|"8e-7"| ion_cyclotron_waves
    linkStyle 14 stroke:#2e7d4f,stroke-width:3px
    ion_cyclotron_exact ---|"5e-4"| ion_cyclotron_tail
    linkStyle 15 stroke:#2e7d4f,stroke-width:3px
    electron_orbit ---|"2.7 %"| electron_capture
    linkStyle 16 stroke:#c99a00,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        alfven_cylinder["Alfven continuum of the cylinder"]
        cyclotron_exact["rays in a slab, absorption of a cold plasma"]
        ion_cyclotron_exact["tunnelling of the fast wave, response of a hot plasma from the orbits"]
    end
    subgraph principles["first principles"]
        alfven_modes["Alfven modes of the 3D equilibrium"]
        cyclotron_layer["full waves in a layered cold plasma"]
        cyclotron_layer_warm["full waves in a layered warm plasma with the Bernstein wave"]
        electron_orbit["relativistic orbit of an electron in a beam of waves"]
        ion_cyclotron_waves["full waves near the gyrofrequencies of the ions"]
        hot_dielectric["dielectric tensor from the distribution function"]
        ion_cyclotron_tail["Fokker-Planck equation of ions heated by ion cyclotron waves"]
    end
    subgraph reduced["reduced models"]
        cyclotron_rays["rays of electron cyclotron waves"]
        cyclotron_passes["rays over several passes with reflection at the wall"]
        cyclotron_background["isotropic background of cyclotron waves"]
        bernstein_rays["rays and absorption of the electron Bernstein wave"]
        conversion_formula["conversion at the cut-off for a long gradient"]
        electron_capture["energy of captured electrons at the breakdown"]
    end
    alfven_cylinder ---|"0.1 %"| alfven_modes
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    cyclotron_exact ---|"1.0 %"| cyclotron_rays
    linkStyle 1 stroke:#c99a00,stroke-width:3px
    hot_dielectric ---|"1.0 %"| cyclotron_rays
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    hot_dielectric ---|"9.6 %"| cyclotron_rays
    linkStyle 3 stroke:#b5452c,stroke-width:3px
    cyclotron_exact ---|"3e-7"| cyclotron_passes
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    cyclotron_passes ---|"0.8 %"| cyclotron_background
    linkStyle 5 stroke:#c99a00,stroke-width:3px
    cyclotron_exact ---|"0.6 %"| cyclotron_layer
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    cyclotron_exact ---|"0.1 %"| cyclotron_layer
    linkStyle 7 stroke:#2e7d4f,stroke-width:3px
    cyclotron_layer ---|"0.9 %"| conversion_formula
    linkStyle 8 stroke:#c99a00,stroke-width:3px
    cyclotron_layer ---|"0.3 %"| cyclotron_layer_warm
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
    hot_dielectric ---|"7e-13"| bernstein_rays
    linkStyle 10 stroke:#2e7d4f,stroke-width:3px
    cyclotron_layer_warm ---|"4.4 %"| bernstein_rays
    linkStyle 11 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_exact ---|"2.9 %"| ion_cyclotron_waves
    linkStyle 12 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_exact ---|"8e-7"| ion_cyclotron_waves
    linkStyle 13 stroke:#2e7d4f,stroke-width:3px
    ion_cyclotron_exact ---|"5e-4"| ion_cyclotron_tail
    linkStyle 14 stroke:#2e7d4f,stroke-width:3px
    electron_orbit ---|"2.7 %"| electron_capture
    linkStyle 15 stroke:#c99a00,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| Alfven continuum of the cylinder and Alfven modes of the 3D equilibrium | frequencies of the continuum | \(m\) \(0\) to \(4\) | 0.1 %, verified | 0.1 % | none, equal equations | incompressible | `alfven_continuum_cylinder` `alfven_global_modes` |
| power of fast ions in an Alfven mode from orbit harmonics and power of fast ions in an Alfven mode from markers | linear power and share of lost ions | \(T_f [keV]\) \(20\) to \(80\) | 0.6 %, verified | 0.7 % | none, equal equations. Cause: statistical error of the markers | field, source of the distribution | `alfven_mc_a3` |
| rays in a slab, absorption of a cold plasma and rays of electron cyclotron waves | path, refraction, optical depth | \(T_e [keV]\) \(0.2\) | 1.0 %, accepted | 1.1 % | temperature in the optical depth. Cause: vanishes in proportion to the temperature | geometrical optics | `ec_waves_slab` `ec_waves_snell` `ec_waves_depth` `ec_waves_absorption` |
| dielectric tensor from the distribution function and rays of electron cyclotron waves | absorption of electron cyclotron waves | \(T_e [keV]\) \(0.17\) to \(10\) | 1.0 %, accepted | 2.0 % | \(T_e/m_ec^2\) in the Hermitian part of the tensor. Cause: missing relativistic term | uniform plasma | `ec_waves_relativistic` |
| dielectric tensor from the distribution function and rays of electron cyclotron waves | absorption of electron cyclotron waves in a hot plasma | \(T_e [keV]\) \(20\) | 9.6 %, open | 4.0 % | \(T_e/m_ec^2\) in the Hermitian part of the tensor. Cause: missing relativistic term | uniform plasma | `ec_waves_relativistic` |
| rays in a slab, absorption of a cold plasma and rays over several passes with reflection at the wall | absorption in every pass and at the wall, field of both modes, reflection at a metal | \(pass\) \(1\) to \(6\) | 3e-7, verified | 1e-6 | none, equal equations | geometrical optics | `ec_passes_bounces` `ec_passes_polarisation` |
| rays over several passes with reflection at the wall and isotropic background of cyclotron waves | share of the plasma in the power after the third pass, rough wall | \(loss at the wall\) \(0.05\) | 0.8 %, accepted | 1.8 % | none, equal equations. Cause: statistical error of the rays | absorption along a ray, torus | `ec_passes_diffuse` |
| rays in a slab, absorption of a cold plasma and full waves in a layered cold plasma | reflection by a jump and by a linear density, collisional loss | \(k_0L\) \(0\) to \(50\) | 0.6 %, accepted | 1.0 % | none, equal equations. Cause: next order of geometrical optics in the loss, 6e-8 without it | none | `ec_slab_fresnel` `ec_slab_airy` `ec_slab_wkb` |
| rays in a slab, absorption of a cold plasma and full waves in a layered cold plasma | reflection at the upper hybrid resonance | \(\beta\) \(0.2\) to \(0.5\) | 0.1 %, verified | 0.8 % | finite distance of the resonance from both ends | none | `ec_slab_budden` |
| full waves in a layered cold plasma and conversion at the cut-off for a long gradient | conversion at the optimal angle and beside it, plane wave, beam, rough layer | \(k_0L\) \(180\) | 0.9 %, accepted | 2.0 % | \((k_0L)^{-1/2}\). Cause: falls by 0.55 for a gradient three times as long | flat layer | `ec_slab_mjolhus` `ec_slab_beam` `ec_slab_rough` |
| full waves in a layered cold plasma and full waves in a layered warm plasma with the Bernstein wave | conversion and power of the Bernstein wave | \(T_e [keV]\) \(0.064\) to \(1.02\) | 0.3 %, verified | 0.4 % | \(T_e/m_ec^2\). Cause: vanishes in proportion to the temperature | flat layer | `ec_slab_warm` |
| dielectric tensor from the distribution function and rays and absorption of the electron Bernstein wave | electrostatic response of a magnetised Maxwellian | \(b\) \(0.01\) to \(5.6\) | 7e-13, verified | 1e-8 | none, equal equations | not relativistic | `ec_bernstein_dispersion` |
| full waves in a layered warm plasma with the Bernstein wave and rays and absorption of the electron Bernstein wave | wave number behind the upper hybrid layer | \(T_e [keV]\) \(6.40\cdot10^{-3}\) to \(0.0256\) | 4.4 %, accepted | 9.2 % | \(b\) and \(\varepsilon_{xy}^2/(\varepsilon_{xx}N^2)\). Cause: electromagnetic part, falls with the temperature | flat layer | `ec_bernstein_full` |
| tunnelling of the fast wave, response of a hot plasma from the orbits and full waves near the gyrofrequencies of the ions | fast wave transmitted through the hybrid resonance of a minority | \(n_H/n_e\) \(0.01\) to \(0.04\) | 2.9 %, accepted | 4.3 % | collisions of the minority, rate 1e-3 of the frequency. Cause: collisions, 0.7 % with the same collisions in both | flat layer, cold ions | `ic_waves_budden` |
| tunnelling of the fast wave, response of a hot plasma from the orbits and full waves near the gyrofrequencies of the ions | field of a current in a uniform hot plasma with an oblique field | \(\lambda\) \(8.00\cdot10^{-3}\) to \(3.4\) | 8e-7, verified | 1e-6 | none, equal equations | Maxwellians with two temperatures | `ic_waves_tensor` `ic_waves_oblique` |
| tunnelling of the fast wave, response of a hot plasma from the orbits and Fokker-Planck equation of ions heated by ion cyclotron waves | power absorbed by a Maxwellian at the first three harmonics, averaged over a surface | \(n\) \(1\) to \(3\) | 5e-4, verified | 6e-4 | none, equal equations | linear theory, Maxwellian | `ic_tail_absorption` |
| relativistic orbit of an electron in a beam of waves and energy of captured electrons at the breakdown | energy of captured electrons at the first and second harmonic | \(\delta/\delta_n\) \(0.6\) to \(0.9\) | 2.7 %, accepted | 4.2 % | period of the motion in the wave over the time in the beam. Cause: finite time in the beam | X mode across the field, no collisions | `ec_startup_orbit` `ec_startup_window` |

## Fast particles

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        ion_cyclotron_tail_exact["energy, pressures and isotropic limit of heated ions"]
    end
    subgraph principles["first principles"]
        island_kinetics["drift kinetics across an island"]
        guiding_centre["orbits of guiding centres"]
        beam_fokker_planck["Fokker-Planck equation of fast ions"]
        beam_wall["beam lines from the grid through the plasma to the triangles of the wall"]:::lonely
        fast_orbits["orbits of fast ions with collisions, losses and charge exchange"]
        ion_cyclotron_tail["Fokker-Planck equation of ions heated by ion cyclotron waves"]
        alpha_friction["friction of a fast ion on Maxwellian electrons"]
    end
    subgraph reduced["reduced models"]
        thin_orbits["trapped orbits of vanishing width"]
        thin_orbits_tokamak["thin orbits of the equivalent tokamak"]
        slowing_down["beam deposition and slowing down"]
        beam_reactions["beam-target reactions over the slowing down"]
    end
    subgraph empirical["empirical laws"]
        alpha_heating["alpha heating with a critical energy"]
    end
    guiding_centre ---|"1e-7"| island_kinetics
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    guiding_centre ---|"1e-11"| thin_orbits
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    thin_orbits ---|"4e-11"| thin_orbits_tokamak
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    beam_fokker_planck ---|"0.2 %"| slowing_down
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    slowing_down ---|"0.9 %"| beam_reactions
    linkStyle 4 stroke:#b5452c,stroke-width:3px
    beam_fokker_planck ---|"0.1 %"| fast_orbits
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    guiding_centre ---|"9e-6"| fast_orbits
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    fast_orbits ---|"5.5 %"| slowing_down
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    alpha_friction ---|"1.9 %"| alpha_heating
    linkStyle 8 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_tail_exact ---|"5e-5"| ion_cyclotron_tail
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
    ion_cyclotron_tail_exact ---|"2.5 %"| ion_cyclotron_tail
    linkStyle 10 stroke:#c99a00,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        ion_cyclotron_tail_exact["energy, pressures and isotropic limit of heated ions"]
    end
    subgraph principles["first principles"]
        island_kinetics["drift kinetics across an island"]
        guiding_centre["orbits of guiding centres"]
        beam_fokker_planck["Fokker-Planck equation of fast ions"]
        beam_wall["beam lines from the grid through the plasma to the triangles of the wall"]:::lonely
        fast_orbits["orbits of fast ions with collisions, losses and charge exchange"]
        ion_cyclotron_tail["Fokker-Planck equation of ions heated by ion cyclotron waves"]
        alpha_friction["friction of a fast ion on Maxwellian electrons"]
    end
    subgraph reduced["reduced models"]
        thin_orbits["trapped orbits of vanishing width"]
        thin_orbits_tokamak["thin orbits of the equivalent tokamak"]
        slowing_down["beam deposition and slowing down"]
        beam_reactions["beam-target reactions over the slowing down"]
    end
    subgraph empirical["empirical laws"]
        alpha_heating["alpha heating with a critical energy"]
    end
    guiding_centre ---|"1e-7"| island_kinetics
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    guiding_centre ---|"1e-11"| thin_orbits
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    thin_orbits ---|"4e-11"| thin_orbits_tokamak
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    beam_fokker_planck ---|"0.2 %"| slowing_down
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    slowing_down ---|"0.9 %"| beam_reactions
    linkStyle 4 stroke:#b5452c,stroke-width:3px
    beam_fokker_planck ---|"0.1 %"| fast_orbits
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    fast_orbits ---|"5.5 %"| slowing_down
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    alpha_friction ---|"1.9 %"| alpha_heating
    linkStyle 7 stroke:#c99a00,stroke-width:3px
    ion_cyclotron_tail_exact ---|"5e-5"| ion_cyclotron_tail
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    ion_cyclotron_tail_exact ---|"2.5 %"| ion_cyclotron_tail
    linkStyle 9 stroke:#c99a00,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| orbits of guiding centres and drift kinetics across an island | change of the helical angle per orbit from shear and drift | \(\lambda/\lambda_c\) \(0.3\) to \(1.07\) | 1e-7, verified | 2e-7 | none, equal equations | none | `dk_island_drift` |
| orbits of guiding centres and trapped orbits of vanishing width | bounce frequency | \(\rho_\theta/a\) \(1.00\cdot10^{-6}\) | 1e-11, verified | 3e-10 | square of the orbit width | none | `boozer_orbit_thin_bounce` `fow_drive_thin_limit` |
| trapped orbits of vanishing width and thin orbits of the equivalent tokamak | bounce time and action | \(\epsilon\) \(0.08\) | 4e-11, verified | 2e-9 | none, equal equations | same quadrature | `model_pairs_orbits` |
| Fokker-Planck equation of fast ions and beam deposition and slowing down | current, pressure and heating of fast ions | \(v/v_c\) \(1\) to \(3\) | 0.2 %, verified | 0.2 % | none, equal equations | Coulomb logarithm, no finite orbits | `neutral_beam` |
| beam deposition and slowing down and beam-target reactions over the slowing down | heat of electrons and ions and D-T reactions of a beam with the same births, from the table of nested_equilibrium and in profile_transport | \(Z_eff\) \(1\) to \(1.8\) | 0.9 %, open | 2e-5 | none, equal equations. Cause: one Coulomb logarithm of the ions in place of one for carbon, 5e-5 without carbon | cross sections, law of slowing down | `neutral_beam` `steady_plasma_beam` |
| Fokker-Planck equation of fast ions and orbits of fast ions with collisions, losses and charge exchange | number, energy and heating of fast ions on thin orbits | \(E/T\) \(200\) to \(300\) | 0.1 %, verified | 0.2 % | none, equal equations. Cause: statistical error of the markers | Coulomb logarithm, Maxwellian plasma | `fast_orbits_slowing` |
| orbits of guiding centres and orbits of fast ions with collisions, losses and charge exchange | canonical momentum on the wall of ions that leave the plasma | \(\rho_\theta/a\) \(0.05\) | 9e-6, verified | 2e-5 | none, equal equations. Cause: field of the chart | motion outside of the plasma | `fast_orbits_outside` |
| orbits of fast ions with collisions, losses and charge exchange and beam deposition and slowing down | heating and density of beam ions on thin orbits | \(E/T\) \(120\) | 5.5 %, accepted | 6.5 % | diffusion in energy, Coulomb logarithm at the energy of birth. Cause: Coulomb logarithm of slower ions and their longer life by diffusion | deposition of the beam | `fast_orbits_surface` |
| friction of a fast ion on Maxwellian electrons and alpha heating with a critical energy | share of the alpha power to the ions | \(T_e [keV]\) \(5\) to \(20\) | 1.9 %, accepted | 3.2 % | speed of the alpha particle over that of the electrons. Cause: friction on electrons up to 6 % below its limit for slow ions | no losses | `model_pairs_alpha` |
| energy, pressures and isotropic limit of heated ions and Fokker-Planck equation of ions heated by ion cyclotron waves | slope of the isotropic distribution of heated hydrogen | \(E [keV]\) \(5\) to \(400\) | 5e-5, verified | 1e-4 | time of scattering over that of slowing down | Coulomb logarithm | `ic_tail_isotropic` |
| energy, pressures and isotropic limit of heated ions and Fokker-Planck equation of ions heated by ion cyclotron waves | energy and pressures of ions that slow down on electrons | \(W/W_{th}\) \(2.5\) to \(25\) | 2.5 %, accepted | 2.6 % | \(v^2/v_e^2\). Cause: finite speed over that of the electrons, 6e-4 left with the terms of second order | Coulomb logarithm | `ic_tail_steady` `ic_tail_anisotropic` |

## Edge and wall

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        test_particles_exact["charge states, atoms in front of a wall, diffusion in a sphere"]
        neutron_exact["neutrons in a sphere, cylinder and ring"]
    end
    subgraph principles["first principles"]
        orbit_monte_carlo["orbits with collisions from the axis to the wall"]
        line_kinetics["drift kinetics along an open field line"]
        wall_kinetics["ion orbits to the wall, continuum"]
        wall_markers["ion orbits to the wall, Monte Carlo"]
        neutron_3d["neutrons on a 3D wall"]
    end
    subgraph reduced["reduced models"]
        edge_line["heat conduction along a field line with radiation"]
        transport_3d["fluid transport in 3D from the axis to the wall"]
        density_limit["radiative limit of the edge density"]:::lonely
    end
    subgraph empirical["empirical laws"]
        two_point["two-point model of the scrape-off layer"]
    end
    edge_line ---|"0.2 %"| two_point
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    transport_3d ---|"1.3 %"| edge_line
    linkStyle 1 stroke:#c99a00,stroke-width:3px
    transport_3d ---|"31 %"| edge_line
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    transport_3d ---|"5e-7"| two_point
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    wall_kinetics ---|"1.3 %"| wall_markers
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    line_kinetics ---|"0.5 %"| transport_3d
    linkStyle 5 stroke:#888888,stroke-width:3px
    line_kinetics ---|"0.2 %"| wall_markers
    linkStyle 6 stroke:#2e7d4f,stroke-width:3px
    test_particles_exact ---|"0.1 %"| orbit_monte_carlo
    linkStyle 7 stroke:#2e7d4f,stroke-width:3px
    test_particles_exact ---|"0.6 %"| orbit_monte_carlo
    linkStyle 8 stroke:#2e7d4f,stroke-width:3px
    test_particles_exact ---|"0.8 %"| orbit_monte_carlo
    linkStyle 9 stroke:#c99a00,stroke-width:3px
    neutron_exact ---|"0.8 %"| neutron_3d
    linkStyle 10 stroke:#c99a00,stroke-width:3px
    neutron_exact ---|"3.1 %"| neutron_3d
    linkStyle 11 stroke:#c99a00,stroke-width:3px
    neutron_3d ---|"3.0 %"| orbit_monte_carlo
    linkStyle 12 stroke:#c99a00,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| heat conduction along a field line with radiation and two-point model of the scrape-off layer | temperature and density at the target | \(P_{rad}/P\) \(0\) | 0.2 %, verified | 0.2 % | radiation along the line | Spitzer conductivity, sheath | `divertor_detachment` `edge_background` |
| fluid transport in 3D from the axis to the wall and heat conduction along a field line with radiation | temperature upstream and at the target of a line with radiation and loss to its sides | \(P_{rad}/P\) \(0.3\) | 1.3 %, accepted | 2.0 % | none, equal equations. Cause: cells in front of the cold plate, order 5/7 | Spitzer conductivity, sheath | `heat_3d_line` `divertor_detachment` |
| fluid transport in 3D from the axis to the wall and heat conduction along a field line with radiation | temperatures of a line with recycling and 2 % of a radiating impurity, attached and detached | \(n [10^{19} m^{-3}]\) \(3\) to \(8\) | 31 %, accepted | 70 % | fit of the losses in the layer in front of the target. Cause: fit | Spitzer conductivity, sheath, radiation of the impurity | `heat_3d_detachment` `divertor_detachment` |
| fluid transport in 3D from the axis to the wall and two-point model of the scrape-off layer | temperature upstream and at the target | \(P_{rad}/P\) \(0\) | 5e-7, verified | 2e-6 | none, equal equations | Spitzer conductivity, sheath | `heat_3d_two_point` |
| ion orbits to the wall, continuum and ion orbits to the wall, Monte Carlo | confinement time and energy of ions lost to a limiter | \(\nu\tau\) \(1\) | 1.3 %, accepted | 2.7 % | none, equal equations. Cause: statistical error of the markers, 1.2 % and 0.8 % | source, no electric field | `edge_wall_torus_slab_limit` `edge_wall_losses` |
| drift kinetics along an open field line and fluid transport in 3D from the axis to the wall | electron heat flux along a line between two plates | \(\lambda/L\) \(6.00\cdot10^{-3}\) | 0.5 %, undecided | 1.3 % | \((\lambda/L_T)^2\) | density, sheath in front of the wall | `edge_line_kinetic_mesh` |
| drift kinetics along an open field line and ion orbits to the wall, Monte Carlo | time of ions between walls behind a sheath | \(\nu\tau\) \(0.3\) to \(3\) | 0.2 %, verified | 0.5 % | none, equal equations. Cause: resolution of the loss cone, extrapolated from two numbers of degrees | rates of the collisions | `edge_line_kinetic_losses` |
| charge states, atoms in front of a wall, diffusion in a sphere and orbits with collisions from the axis to the wall | share of the charge states | \(z\) \(0\) to \(4\) | 0.1 %, verified | 0.4 % | none, equal equations. Cause: statistical error of the markers | rate coefficients | `plasma_mc_states` |
| charge states, atoms in front of a wall, diffusion in a sphere and orbits with collisions from the axis to the wall | density of atoms in front of a wall | \(x\nu/v\) \(0\) to \(2\) | 0.6 %, verified | 1.0 % | none, equal equations. Cause: curvature of the wall, 0.2 %, and statistics | rate coefficients | `plasma_mc_penetration` |
| charge states, atoms in front of a wall, diffusion in a sphere and orbits with collisions from the axis to the wall | particles left in a sphere after diffusion across a toroidal field | \(Dt/a^2\) \(0.05\) to \(0.25\) | 0.8 %, accepted | 1.3 % | none, equal equations. Cause: statistical error of the markers | none | `plasma_mc_sphere` |
| neutrons in a sphere, cylinder and ring and neutrons on a 3D wall | neutron load of a sphere with a source at the distance e from the centre, and of a ring | \(e/a\) \(0\) to \(0.4\) | 0.8 %, accepted | 1.2 % | none, equal equations. Cause: the flat facets of the sphere lie 0.6 % of the radius inside | no scattering | `neutron_load_sphere` `neutron_load_ring` |
| neutrons in a sphere, cylinder and ring and neutrons on a 3D wall | neutron load of a torus against a cylinder | \(a/R_0\) \(0.02\) to \(0.04\) | 3.1 %, accepted | 4.1 % | \(a/R_0\). Cause: proportional to the inverse aspect ratio | no scattering | `neutron_load_cylinder` |
| neutrons on a 3D wall and orbits with collisions from the axis to the wall | neutron load of the cells of a concave helical wall | \(E_n [MeV]\) \(14.1\) | 3.0 %, accepted | 3.2 % | none, equal equations. Cause: statistical error of the neutrons per cell | triangles of the wall, no scattering | `neutron_load_flights` |

## Burn and power balance

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        profile_exact["profiles of constant conductivity"]
        radiating_cylinder["radiating plasma as an initial value problem"]
    end
    subgraph principles["first principles"]
        reaction_rates["fusion cross sections averaged over energies"]
        bremsstrahlung_qed["bremsstrahlung from cross sections"]
    end
    subgraph reduced["reduced models"]
        profile_solver["steady profiles of temperature and density"]
        profile_evolution["profiles of temperature and density in time"]
        profile_limit["largest density with steady profiles"]
        beam_reactions["beam-target reactions over the slowing down"]
        pellet_ablation["pellet ablation, deposition and drift"]:::lonely
    end
    subgraph empirical["empirical laws"]
        confinement_law["scaling laws of the energy confinement"]
        zero_d["0-D power balance"]
        reactivity_fit["fitted reactivity of D-T (Bosch and Hale)"]
        bremsstrahlung_fit["bremsstrahlung law of the profile solver"]
    end
    profile_solver ---|"11 %"| confinement_law
    linkStyle 0 stroke:#c99a00,stroke-width:3px
    profile_exact ---|"2e-15"| profile_solver
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    profile_exact ---|"2e-4"| profile_evolution
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    radiating_cylinder ---|"1e-5"| profile_limit
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    profile_limit ---|"1.2 %"| profile_evolution
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    profile_solver ---|"2e-15"| profile_evolution
    linkStyle 5 stroke:#2e7d4f,stroke-width:3px
    profile_solver ---|"9.8 %"| zero_d
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    profile_solver ---|"2.5 %"| zero_d
    linkStyle 7 stroke:#b5452c,stroke-width:3px
    reaction_rates ---|"0.8 %"| reactivity_fit
    linkStyle 8 stroke:#c99a00,stroke-width:3px
    reaction_rates ---|"5e-4"| beam_reactions
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
    reaction_rates ---|"3.3 %"| reactivity_fit
    linkStyle 10 stroke:#c99a00,stroke-width:3px
    profile_solver ---|"2e-7"| zero_d
    linkStyle 11 stroke:#2e7d4f,stroke-width:3px
    profile_solver ---|"2e-4"| zero_d
    linkStyle 12 stroke:#2e7d4f,stroke-width:3px
    bremsstrahlung_qed ---|"0.2 %"| bremsstrahlung_fit
    linkStyle 13 stroke:#b5452c,stroke-width:3px
    bremsstrahlung_qed ---|"0.2 %"| bremsstrahlung_fit
    linkStyle 14 stroke:#b5452c,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        profile_exact["profiles of constant conductivity"]
        radiating_cylinder["radiating plasma as an initial value problem"]
    end
    subgraph principles["first principles"]
        reaction_rates["fusion cross sections averaged over energies"]
        bremsstrahlung_qed["bremsstrahlung from cross sections"]
    end
    subgraph reduced["reduced models"]
        profile_solver["steady profiles of temperature and density"]
        profile_evolution["profiles of temperature and density in time"]
        profile_limit["largest density with steady profiles"]
        beam_reactions["beam-target reactions over the slowing down"]
        pellet_ablation["pellet ablation, deposition and drift"]:::lonely
    end
    subgraph empirical["empirical laws"]
        zero_d["0-D power balance"]
        reactivity_fit["fitted reactivity of D-T (Bosch and Hale)"]
        bremsstrahlung_fit["bremsstrahlung law of the profile solver"]
    end
    profile_exact ---|"2e-15"| profile_solver
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    profile_exact ---|"2e-4"| profile_evolution
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    radiating_cylinder ---|"1e-5"| profile_limit
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    profile_limit ---|"1.2 %"| profile_evolution
    linkStyle 3 stroke:#c99a00,stroke-width:3px
    profile_solver ---|"2e-15"| profile_evolution
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    profile_solver ---|"9.8 %"| zero_d
    linkStyle 5 stroke:#c99a00,stroke-width:3px
    reaction_rates ---|"0.8 %"| reactivity_fit
    linkStyle 6 stroke:#c99a00,stroke-width:3px
    reaction_rates ---|"5e-4"| beam_reactions
    linkStyle 7 stroke:#2e7d4f,stroke-width:3px
    reaction_rates ---|"3.3 %"| reactivity_fit
    linkStyle 8 stroke:#c99a00,stroke-width:3px
    profile_solver ---|"2e-7"| zero_d
    linkStyle 9 stroke:#2e7d4f,stroke-width:3px
    profile_solver ---|"2e-4"| zero_d
    linkStyle 10 stroke:#2e7d4f,stroke-width:3px
    bremsstrahlung_qed ---|"0.2 %"| bremsstrahlung_fit
    linkStyle 11 stroke:#b5452c,stroke-width:3px
    bremsstrahlung_qed ---|"0.2 %"| bremsstrahlung_fit
    linkStyle 12 stroke:#b5452c,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| steady profiles of temperature and density and scaling laws of the energy confinement | exponent of the gyroradius in \(B\tau_E\) at constant \(\beta\), \(\nu_*\) | \(\rho_*/\rho_{*0}\) \(0.94\) to \(1\) | 11 %, accepted | 14 % | transport with other scaling than gyro-Bohm. Cause: the law gives -2.69, gyro-Bohm transport -3 | none | `model_pairs_similarity` `scaling_law` |
| profiles of constant conductivity and steady profiles of temperature and density | temperatures at constant conductivity | \(T_{edge}/T_0\) \(0.01\) to \(0.1\) | 2e-15, verified | 1e-10 | none, equal equations | none | `profile_transport_parabola` `profile_transport_sources` |
| profiles of constant conductivity and profiles of temperature and density in time | decay of temperatures and density, heat pulse | \(t/\tau\) \(0\) to \(1\) | 2e-4, verified | 2e-4 | none, equal equations. Cause: second order in cells and steps | none | `profile_evolution_decay` `profile_evolution_pulse` |
| radiating plasma as an initial value problem and largest density with steady profiles | largest density with a steady state, without and with heating | \(cells\) \(100\) to \(400\) | 1e-5, verified | 2e-5 | none, equal equations. Cause: second order in the cells | cooling factor of carbon | `profile_limit_cylinder` `profile_limit_heated` |
| largest density with steady profiles and profiles of temperature and density in time | time until the plasma collapses just above its largest density | \(n/n_{lim} - 1\) \(6.00\cdot10^{-5}\) to \(2.50\cdot10^{-4}\) | 1.2 %, accepted | 1.7 % | \(\sqrt{n/n_{lim}-1}\). Cause: next order of the expansion at the limit | fluxes and sources | `profile_limit_passage` |
| steady profiles of temperature and density and profiles of temperature and density in time | temperatures and density long after a change of the sources | \(t/\tau_E\) \(1.00\cdot10^{4}\) | 2e-15, verified | 2e-11 | \(e^{-t/\tau_E}\) | fluxes and sources | `profile_evolution_steady` |
| steady profiles of temperature and density and 0-D power balance | fusion power | \(T_b [keV]\) \(5\) to \(15.5\) | 9.8 %, accepted | 10 % | curvature of \(\langle\sigma v\rangle/T^2\) over the profile. Cause: the maximum near 14 keV lies above its average over the profile | reactivity, equal temperatures, pure fuel | `model_pairs_fusion` |
| steady profiles of temperature and density and 0-D power balance | powers, energy and helium of a steady burning plasma at the same confinement time | \(n [m^{-3}]\) \(1.00\cdot10^{20}\), \(P_{aux} [MW]\) \(50\) | 2.5 %, open | 1e-7 | shape of the temperature beyond peaking and edge value, not given. Cause: shape of the temperature | confinement time, ratio of the temperatures, composition, reactivity, radiation | `operating_map` |
| fusion cross sections averaged over energies and fitted reactivity of D-T (Bosch and Hale) | reactivity of D-T | \(T_i [keV]\) \(2\) to \(50\) | 0.8 %, accepted | 1.0 % | difference of two fits of the cross sections. Cause: cross section and reactivity are fitted separately | measured cross sections | `fusion_reactivity` |
| fusion cross sections averaged over energies and beam-target reactions over the slowing down | reactions of one beam ion while it slows down, all four reactions | \(E_0 [keV]\) \(120\) | 5e-4, verified | 0.1 % | none, equal equations. Cause: time step of the path | cross sections, law of slowing down | `beam_fusion` |
| fusion cross sections averaged over energies and fitted reactivity of D-T (Bosch and Hale) | reactivities of D-D and D-He3 | \(T_i [keV]\) \(5\) to \(50\) | 3.3 %, accepted | 4.5 % | published errors of the two fits for D-He3, 2.0 and 2.5 percent. Cause: cross section and reactivity are fitted separately | measured cross sections | `fuel_mixture` |
| steady profiles of temperature and density and 0-D power balance | reactions of each channel in a mixture of H, D, T and He-3 with helium and an impurity | \(T_i [keV]\) \(50\) | 2e-7, verified | 3e-7 | none for flat profiles | reactivity, charge balance written twice | `fuel_mixture` |
| steady profiles of temperature and density and 0-D power balance | reactions of D and T beams at full and half energy with a mixture of H, D, T and He-3, peaked profiles | \(<T_e> [keV]\) \(10\) | 2e-4, verified | 0.1 % | interpolation over the density, no ash. Cause: interpolation over the density | reactions of one fast ion, mixture, shapes of the profiles | `fuel_mixture` |
| bremsstrahlung from cross sections and bremsstrahlung law of the profile solver | bremsstrahlung of electrons at ions | \(T_e [keV]\) \(1.25\) to \(20\) | 0.2 %, open | 0.1 % | error of the fit. Cause: fit | Born approximation | `model_pairs_radiation` |
| bremsstrahlung from cross sections and bremsstrahlung law of the profile solver | bremsstrahlung with collisions of electrons | \(T_e [keV]\) \(1.25\) to \(20\) | 0.2 %, open | 0.1 % | error of the fit, 2.5 percent of the part between electrons at 20 keV. Cause: fit | Born approximation | `model_pairs_radiation` |

## Disruptions

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph principles["first principles"]
        collision_operator["Coulomb collision operator"]
        runaway_kinetics["relativistic kinetic equation of electrons"]
        relativistic_friction["relativistic collisional friction"]
    end
    subgraph reduced["reduced models"]
        cyclotron_current["current driven by electron cyclotron waves"]
        runaway_diffusion["current quench with runaway electrons"]
        current_diffusion["diffusion of the current"]
    end
    current_diffusion ---|"6e-5"| runaway_diffusion
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    relativistic_friction ---|"3e-4"| runaway_diffusion
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
    runaway_kinetics ---|"12 %"| runaway_diffusion
    linkStyle 2 stroke:#c99a00,stroke-width:3px
    runaway_kinetics ---|"21 %"| runaway_diffusion
    linkStyle 3 stroke:#888888,stroke-width:3px
    runaway_kinetics ---|"21 %"| runaway_diffusion
    linkStyle 4 stroke:#c99a00,stroke-width:3px
    runaway_kinetics ---|"0.1 %"| runaway_diffusion
    linkStyle 5 stroke:#c99a00,stroke-width:3px
    runaway_kinetics ---|"6e-4"| collision_operator
    linkStyle 6 stroke:#b5452c,stroke-width:3px
    runaway_kinetics ---|"3e-4"| cyclotron_current
    linkStyle 7 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| diffusion of the current and current quench with runaway electrons | decay of the current without runaway electrons | \(I_{RE}/I_p\) \(0\) | 6e-5, verified | 2e-4 | none in this limit | Spitzer resistivity | `current_quench_diffusion` `current_diffusion_cylinder` `current_quench_surfaces` |
| relativistic collisional friction and current quench with runaway electrons | smallest friction, critical field | \(T_e/m_ec^2\) \(1.00\cdot10^{-5}\) to \(1.00\cdot10^{-4}\) | 3e-4, verified | 4e-4 | temperature of the plasma | Coulomb logarithm | `current_quench_friction` |
| relativistic kinetic equation of electrons and current quench with runaway electrons | growth of runaway electrons with neon | \(E/E_{eff}\) \(2\) to \(20\), \(n_{Ne}/n_D\) \(1\) | 12 %, accepted | 21 % | error of the law stated by its authors. Cause: fit | screening by bound electrons, source of the avalanche | `model_pairs_avalanche` `runaway_kinetics_threshold` |
| relativistic kinetic equation of electrons and current quench with runaway electrons | growth of runaway electrons in hydrogen | \(E/E_{eff}\) \(2\) to \(20\) | 21 %, undecided | 21 % | error of the law stated by its authors | source of the avalanche | `model_pairs_avalanche` |
| relativistic kinetic equation of electrons and current quench with runaway electrons | growth of runaway electrons near the critical field | \(E/E_{eff}\) \(1.2\) to \(2\) | 21 %, accepted | 21 % | error of the law stated by its authors. Cause: fit | source of the avalanche, threshold term fitted to the first model | `model_pairs_avalanche` |
| relativistic kinetic equation of electrons and current quench with runaway electrons | Dreicer rate with neon | \(E/E_D\) \(0.027\) to \(0.045\) | 0.1 %, accepted | 10 % | interpolation. Cause: interpolation | interpolated solutions of the first model | `runaway_kinetics_interpolation` |
| relativistic kinetic equation of electrons and Coulomb collision operator | conductivity with trapped electrons, momentum returned in the first Legendre degree | \(f_t\) \(0.25\) to \(0.75\) | 6e-4, open | 1e-4 | none, equal equations. Cause: mesh of the first model | none | `model_pairs_resistance` |
| relativistic kinetic equation of electrons and current driven by electron cyclotron waves | conductivity at 5 and 25 keV, momentum returned in the first Legendre degree | \(f_t\) \(0\) to \(0.65\) | 3e-4, verified | 4e-4 | none, equal equations. Cause: mesh of the first model | kernel of the collisions between electrons | `current_drive_trapped` |

## Coils, blanket and power plant

### Tokamak

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        coil_lines["field of lines of current by the law of Biot and Savart"]
        elastic_exact["rotating elastic tube, inductance of a ring"]
        plasma_ring["perfectly conducting elliptic ring"]
    end
    subgraph reduced["reduced models"]
        coil_section["curved conductor of rectangular section"]
        coil_legs["straight legs of rectangular section"]
        coil_vault["inner legs as a cylinder of elastic layers"]
        plasma_inductance["fit of the external inductance"]
    end
    coil_lines ---|"2e-5"| coil_legs
    linkStyle 0 stroke:#2e7d4f,stroke-width:3px
    coil_lines ---|"0.4 %"| coil_section
    linkStyle 1 stroke:#c99a00,stroke-width:3px
    coil_legs ---|"6e-4"| coil_section
    linkStyle 2 stroke:#2e7d4f,stroke-width:3px
    elastic_exact ---|"1e-9"| coil_vault
    linkStyle 3 stroke:#2e7d4f,stroke-width:3px
    elastic_exact ---|"2e-4"| coil_section
    linkStyle 4 stroke:#2e7d4f,stroke-width:3px
    plasma_ring ---|"1.3 %"| plasma_inductance
    linkStyle 5 stroke:#c99a00,stroke-width:3px
```

### Stellarator

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        coil_lines["field of lines of current by the law of Biot and Savart"]
        elastic_exact["rotating elastic tube, inductance of a ring"]
    end
    subgraph reduced["reduced models"]
        coil_section["curved conductor of rectangular section"]
    end
    coil_lines ---|"0.4 %"| coil_section
    linkStyle 0 stroke:#c99a00,stroke-width:3px
    elastic_exact ---|"2e-4"| coil_section
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| field of lines of current by the law of Biot and Savart and straight legs of rectangular section | largest field at 16 straight legs | \(n\) \(16\) | 2e-5, verified | 0.2 % | none, equal equations. Cause: extrapolation of the sum over lines | infinite length | `magnets_legs` |
| field of lines of current by the law of Biot and Savart and curved conductor of rectangular section | largest field at a circular coil | \(d/R\) \(0.15\) | 0.4 %, accepted | 2.5 % | \((d/R)^2\). Cause: curvature beyond first order | uniform current density | `magnets_circle` |
| straight legs of rectangular section and curved conductor of rectangular section | largest field half way up the straight legs | \(d/D\) \(0.32\) | 6e-4, verified | 0.4 % | neighbours at the distance \(D\) as lines, \((w^2-d^2)/12D^2\). Cause: neighbours as lines, length of the legs | field of a bar | `magnets_racetrack` |
| rotating elastic tube, inductance of a ring and inner legs as a cylinder of elastic layers | stresses of a tube under a body force | \(r_2/r_1\) \(2.5\) | 1e-9, verified | 1e-9 | none, equal equations. Cause: bound of the test | linear elasticity | `coil_stress_tube` |
| rotating elastic tube, inductance of a ring and curved conductor of rectangular section | inductance of a ring with rectangular section | \(d/R\) \(0.06\) | 2e-4, verified | 0.2 % | geometric mean distance of a rectangle. Cause: fit | uniform current density | `coil_stress_ring` |
| perfectly conducting elliptic ring and fit of the external inductance | inductance, flux of a vertical field | \(a/R\) \(0.1\) to \(0.5\) | 1.3 %, accepted | 1.5 % | fit for elongations 1 to 2.2. Cause: fit | surface current | `plant_ring` |

## Foundations and other fields of physics

```mermaid
flowchart TB
    classDef default fill:#ffffff,stroke:#777777,color:#111111
    classDef lonely fill:#ffffff,stroke:#b5452c,stroke-dasharray:4 4,color:#111111
    subgraph exact["exact solutions"]
        gravity_exact["Plummer sphere, virial theorem"]
    end
    subgraph principles["first principles"]
        nbody_gravity["self-gravitating particles"]
        qumond["modified gravity (QUMOND)"]
        qcd["QCD and quark-gluon plasma"]:::lonely
        unified["grand unification, quantum gravity, strings"]:::lonely
    end
    gravity_exact ---|"2.4 %"| nbody_gravity
    linkStyle 0 stroke:#c99a00,stroke-width:3px
    gravity_exact ---|"6e-4"| qumond
    linkStyle 1 stroke:#2e7d4f,stroke-width:3px
```

| Models | Common quantity | Range | Found | Explained | Neglected term, cause | Shared, not checked | Tests |
|---|---|---|---|---|---|---|---|
| Plummer sphere, virial theorem and self-gravitating particles | virial ratio and energy of a Plummer sphere | \(1/\sqrt N\) \(0.03\) | 2.4 %, accepted | 3.0 % | none, equal equations. Cause: finite number of particles | softened force | `plummer_equilibrium` |
| Plummer sphere, virial theorem and modified gravity (QUMOND) | potential of a Plummer sphere | \(g/a_0\) \(1.00\cdot10^{-5}\) to \(1\) | 6e-4, verified | 8e-4 | none, equal equations | none | `qumond_limits` |

## Gaps

| Model | Missing |
|---|---|
| 3D equilibrium with islands | island with pressure gradient against an evolution |
| isotropic pressure \((p_\parallel+p_\perp)/2\) in place of fast ions | stellarators only in a benchmark script |
| thin resistive wall around a plasma | the circuits of the vertical instability with the same wall |
| height and width of the pedestal | not implemented. The ideal modes of the edge exist, the width needs kinetic ballooning modes and measurements |
| nonlinear visco-resistive MHD | Hall and two-fluid terms |
| drift kinetics across an island | published threshold of small islands |
| drift kinetics with moments of the collisions, impurities | rotation, measured neoclassical flux |
| orbits with collisions from the axis to the wall | fluid transport at high collisionality with orbits |
| gyrokinetics of a flux tube | nonlinear fluxes against the laws of the profile solver |
| critical gradient from averages along field lines | stiffness is a fit to published runs, unchecked by an own nonlinear run |
| drift waves in a fluid (Hasegawa-Wakatani) | nonlinear state against gyrokinetics |
| quasilinear and gyrofluid fluxes | saturation rule against nonlinear fluxes |
| scaling laws of the energy confinement | the law of stellarators against the profile solver |
| rays of electron cyclotron waves | full waves in small beams |
| current driven by electron cyclotron waves | finite collision frequency, several passes, measured current |
| rays over several passes with reflection at the wall | measured profiles and tiles of a multi-pass discharge |
| full waves in a layered cold plasma | curved layers |
| full waves in a layered warm plasma with the Bernstein wave | all orders in the Larmor radius |
| rays and absorption of the electron Bernstein wave | relativistic mass in the refraction, collisions |
| energy of captured electrons at the breakdown | avalanche, time of the breakdown, warm electrons |
| full waves near the gyrofrequencies of the ions | other distributions than Maxwellians, several toroidal modes in a stellarator |
| beam lines from the grid through the plasma to the triangles of the wall | no second model of beam atoms with a wall and the same cross sections |
| orbits of fast ions with collisions, losses and charge exchange | wall of a stellarator, rotation |
| Fokker-Planck equation of ions heated by ion cyclotron waves | orbits of finite width, collisions of the heated ions with each other |
| radiative limit of the edge density | a local density at the edge. The measured law holds for the line average, so both have no common quantity |
| profiles of temperature and density in time | species and equilibrium in time |
| largest density with steady profiles | transport of the charge states of the impurity |
| pellet ablation, deposition and drift | no second model of ablation or drift |
| current quench with runaway electrons | losses in stochastic fields, 3D wall |
| relativistic kinetic equation of electrons | finite orbits, losses |
| self-gravitating particles | post-Newtonian terms are not implemented |
| QCD and quark-gluon plasma | not implemented (model ladder, step L5) |
| grand unification, quantum gravity, strings | no prediction for a plasma to compare |
