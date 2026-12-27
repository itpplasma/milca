---
title: Equilibrium and stability
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->


## Map

An arrow runs from a quantity to one that depends on it, with the exponent. Colour of the arrow head's box: error of the relation, green below 10 %, yellow below 40 %, red above.

```mermaid
flowchart LR
    classDef firm fill:#cfe8d5,stroke:#2e7d4f,color:#111111
    classDef fair fill:#fbeec2,stroke:#a67c00,color:#111111
    classDef sand fill:#f6cfc4,stroke:#b5452c,color:#111111
    classDef input fill:#ffffff,stroke:#777777,color:#111111
    alfven_speed["Alfven speed"]:::firm
    sound_speed["ion sound speed"]:::sand
    alfven_time["major radius over Alfven speed"]:::firm
    sound_time["major radius over sound speed"]:::firm
    resistive_time["resistive diffusion time of the minor radius"]:::firm
    current_relaxation_time["decay time of the slowest current mode"]:::sand
    lundquist_number["resistive time over Alfven time"]:::firm
    viscous_time["momentum confinement time"]:::sand
    kinematic_viscosity["effective perpendicular kinematic viscosity"]:::sand
    magnetic_prandtl["viscosity over magnetic diffusivity"]:::firm
    beta_poloidal["average pressure over poloidal magnetic pressure"]:::firm
    beta_normalized["normalised beta, percent m T/MA"]:::firm
    safety_factor["safety factor"]:::firm
    core_safety_factor["safety factor in the inner half of the plasma"]:::fair
    poloidal_field["poloidal magnetic field"]:::fair
    iota_change["change of the edge transform by a toroidal current"]:::firm
    internal_inductance["normalised internal inductance"]:::fair
    poloidal_energy["energy of the poloidal field inside the plasma"]:::firm
    vertical_field["vertical field that holds the plasma ring"]:::firm
    axis_shift["Shafranov shift of the axis"]:::fair
    axis_shift_ratio["Shafranov shift over minor radius"]:::fair
    mhd_time_ratio["collision number of the ideal closure"]:::fair
    mhd_gyro_parameter["ion gyroradius over minor radius in the ideal ordering"]:::fair
    mhd_resistive_parameter["resistive number of the ideal ordering"]:::fair
    pressure_rate["change of the pressure along the motion"]:::sand
    zpinch_gradient_limit["largest stable -d ln p/d ln r with closed field lines"]:::fair
    current_limit["largest plasma current for the external kink"]:::fair
    pressure_gradient_limit["largest stable pressure gradient"]:::sand
    beta_limit["largest stable beta"]:::fair
    beta_equilibrium_limit["beta at which the shift reaches half the minor radius"]:::fair
    elongation_limit["largest controllable elongation"]:::fair
    field_perturbation["resonant or non-axisymmetric field over B in the plasma"]:::sand
    wall_mode_growth["growth rate of the resistive wall mode"]:::sand
    wall_mode_rotation["rotation times Alfven time needed to stabilise the wall mode"]:::sand
    vertical_growth_rate["growth rate of the vertical instability"]:::sand
    tearing_growth_rate["linear growth rate of a tearing mode"]:::sand
    kink_growth_rate["growth rate of the resistive internal kink"]:::sand
    island_width["full width of a magnetic island"]:::fair
    island_overlap["island width over distance of the resonances"]:::fair
    reconnected_field["resonant radial field over B that is reconnected"]:::sand
    layer_time["reconnection time of the visco-resistive layer"]:::sand
    flattening_width["island width at which parallel conduction flattens the temperature"]:::sand
    ntm_beta_threshold["poloidal beta below which the neoclassical mode decays"]:::sand
    sawtooth_crash_time["duration of the temperature crash"]:::sand
    sawtooth_period["time between sawtooth crashes"]:::sand
    inversion_radius["radius of the sawtooth inversion"]:::fair
    error_field_threshold["n = 1 overlap field over B at the onset of a locked mode"]:::sand
    error_field_threshold_n2["n = 2 overlap field over B at the onset of a locked mode"]:::sand
    edge_overlap_threshold["edge overlap field over B at the suppression of edge localised modes"]:::sand
    vacuum_perturbation["the same without plasma"]:::sand
    interchange_amplitude["edge mode amplitude over B"]:::sand
    fishbone_threshold["alpha over thermal pressure at which fishbones start"]:::sand
    fishbone_ratio["alpha pressure over the fishbone threshold"]:::firm
    core_resistive_time["resistive diffusion time of the region inside q = 1"]:::firm
    sawtooth_period_ratio["sawtooth period over the resistive time inside q = 1"]:::firm
    sawtooth_beta_limit["normalised beta at which a sawtooth crash starts a neoclassical tearing mode"]:::fair
    coil_build_tolerance["standard deviation of the coil shape that doubles the symmetry error"]:::sand
    thermal_quench_time["duration of the fast loss of thermal energy"]:::sand
    current_quench_time["linear decay time of the current"]:::fair
    halo_peaking["toroidal peaking of the halo current"]:::fair
    disruption_force["vertical force on the vessel"]:::sand
    sideways_force["horizontal force on the vessel"]:::sand
    disruptive_mode_field["amplitude of a locked mode that starts the thermal quench"]:::fair
    runaway_critical_field["electric field below which no runaway electrons exist"]:::sand
    runaway_log_gain["logarithm of the avalanche gain"]:::sand
    runaway_seed["share of the electrons that run away in the thermal quench"]:::sand
    runaway_loss_time["loss time of relativistic electrons in a stochastic field"]:::sand
    runaway_orbit_shift["shift of the orbit of a relativistic electron from its flux surface"]:::fair
    runaway_energy["mean energy of an avalanche of runaway electrons"]:::fair
    magnetic_field["magnetic field on axis"]:::input
    magnetic_field -->|"1"| alfven_speed
    density["electron density"]:::input
    density -->|"-0.5"| alfven_speed
    ion_mass["mean ion mass"]:::input
    ion_mass -->|"-0.5"| alfven_speed
    pressure["plasma pressure"]:::input
    pressure -->|"0.5"| sound_speed
    density -->|"-0.5"| sound_speed
    ion_mass -->|"-0.5"| sound_speed
    major_radius["major radius"]:::input
    major_radius -->|"1"| alfven_time
    alfven_speed -->|"-1"| alfven_time
    major_radius -->|"1"| sound_time
    sound_speed -->|"-1"| sound_time
    minor_radius["minor radius"]:::input
    minor_radius -->|"2"| resistive_time
    resistivity["parallel resistivity"]:::input
    resistivity -->|"-1"| resistive_time
    resistive_time -->|"1"| current_relaxation_time
    resistive_time -->|"1"| lundquist_number
    alfven_time -->|"-1"| lundquist_number
    minor_radius -->|"2"| viscous_time
    kinematic_viscosity -->|"-1"| viscous_time
    heat_diffusivity["effective heat diffusivity"]:::input
    heat_diffusivity -->|"1"| kinematic_viscosity
    kinematic_viscosity -->|"1"| magnetic_prandtl
    resistivity -->|"-1"| magnetic_prandtl
    pressure -->|"1"| beta_poloidal
    poloidal_field -->|"-2"| beta_poloidal
    beta["volume average of the plasma beta"]:::input
    beta -->|"1"| beta_normalized
    minor_radius -->|"1"| beta_normalized
    magnetic_field -->|"1"| beta_normalized
    plasma_current["plasma current"]:::input
    plasma_current -->|"-1"| beta_normalized
    rotational_transform["rotational transform over 2 pi"]:::input
    rotational_transform -->|"-1"| safety_factor
    rotational_transform -->|"-1"| core_safety_factor
    plasma_current -->|"1"| poloidal_field
    minor_radius -->|"-1"| poloidal_field
    elongation["elongation"]:::input
    elongation -->|"-0.743"| poloidal_field
    minor_radius -->|"2"| safety_factor
    magnetic_field -->|"1"| safety_factor
    major_radius -->|"-1"| safety_factor
    plasma_current -->|"-1"| safety_factor
    elongation -->|"1.545"| safety_factor
    triangularity["triangularity"]:::input
    triangularity -->|"0.201"| safety_factor
    aspect_ratio["aspect ratio"]:::input
    aspect_ratio -->|"-0.246"| safety_factor
    major_radius -->|"1"| iota_change
    bootstrap_current["bootstrap current"]:::input
    bootstrap_current -->|"1"| iota_change
    minor_radius -->|"-2"| iota_change
    magnetic_field -->|"-1"| iota_change
    safety_factor_ratio["edge over axis safety factor"]:::input
    safety_factor_ratio -->|"0.632"| internal_inductance
    major_radius -->|"1"| poloidal_energy
    internal_inductance -->|"1"| poloidal_energy
    plasma_current -->|"2"| poloidal_energy
    plasma_current -->|"1"| vertical_field
    major_radius -->|"-1"| vertical_field
    beta_poloidal -->|"0.247"| vertical_field
    internal_inductance -->|"0.15"| vertical_field
    aspect_ratio -->|"0.353"| vertical_field
    minor_radius -->|"2"| axis_shift
    major_radius -->|"-1"| axis_shift
    beta_poloidal -->|"0.622"| axis_shift
    internal_inductance -->|"0.378"| axis_shift
    beta -->|"1"| axis_shift_ratio
    safety_factor -->|"2"| axis_shift_ratio
    aspect_ratio -->|"1"| axis_shift_ratio
    beta -->|"1"| axis_shift_ratio
    rotational_transform -->|"-2"| axis_shift_ratio
    aspect_ratio -->|"1"| axis_shift_ratio
    electron_temperature["electron temperature"]:::input
    electron_temperature -->|"2"| mhd_time_ratio
    density -->|"-1"| mhd_time_ratio
    minor_radius -->|"-1"| mhd_time_ratio
    beta -->|"0.5"| mhd_gyro_parameter
    density -->|"-0.5"| mhd_gyro_parameter
    minor_radius -->|"-1"| mhd_gyro_parameter
    beta -->|"1"| mhd_resistive_parameter
    minor_radius -->|"-1"| mhd_resistive_parameter
    electron_temperature -->|"-2"| mhd_resistive_parameter
    pressure -->|"1"| pressure_rate
    compression_rate["divergence of the velocity"]:::input
    compression_rate -->|"1"| pressure_rate
    beta_poloidal -->|"-0.182"| zpinch_gradient_limit
    minor_radius -->|"2"| current_limit
    magnetic_field -->|"1"| current_limit
    major_radius -->|"-1"| current_limit
    elongation -->|"1.5"| current_limit
    magnetic_field -->|"2"| pressure_gradient_limit
    magnetic_shear["magnetic shear"]:::input
    magnetic_shear -->|"2"| pressure_gradient_limit
    minor_radius -->|"-1"| pressure_gradient_limit
    plasma_current -->|"1"| beta_limit
    minor_radius -->|"-1"| beta_limit
    magnetic_field -->|"-1"| beta_limit
    internal_inductance -->|"1"| beta_limit
    aspect_ratio -->|"-1"| beta_equilibrium_limit
    safety_factor -->|"-2"| beta_equilibrium_limit
    rotational_transform -->|"2"| beta_equilibrium_limit
    aspect_ratio -->|"-1"| beta_equilibrium_limit
    aspect_ratio -->|"0"| beta_limit
    aspect_ratio -->|"0"| elongation_limit
    vacuum_perturbation -->|"1"| field_perturbation
    nowall_fraction["beta over the limit without wall"]:::input
    nowall_fraction -->|"1"| field_perturbation
    wall_time["resistive time of the wall"]:::input
    wall_time -->|"-1"| wall_mode_growth
    wall_fraction["position between the limits without and with ideal wall"]:::input
    wall_fraction -->|"2"| wall_mode_growth
    aspect_ratio -->|"0"| wall_mode_rotation
    wall_time -->|"-1"| vertical_growth_rate
    decay_index_ratio["field decay index over its critical value"]:::input
    decay_index_ratio -->|"2"| vertical_growth_rate
    current_diffusion_drive["minor radius times jump of the logarithmic derivative, positive if unstable"]:::input
    current_diffusion_drive -->|"0.8"| tearing_growth_rate
    toroidal_mode["toroidal mode number"]:::input
    toroidal_mode -->|"0.4"| tearing_growth_rate
    magnetic_shear -->|"0.4"| tearing_growth_rate
    resistive_time -->|"-0.6"| tearing_growth_rate
    alfven_time -->|"-0.4"| tearing_growth_rate
    toroidal_mode -->|"0.6667"| kink_growth_rate
    magnetic_shear -->|"0.6667"| kink_growth_rate
    resistive_time -->|"-0.3333"| kink_growth_rate
    alfven_time -->|"-0.6667"| kink_growth_rate
    reconnected_field -->|"0.5"| island_width
    major_radius -->|"0.5"| island_width
    minor_radius -->|"0.5"| island_width
    safety_factor -->|"0.5"| island_width
    poloidal_mode["poloidal mode number"]:::input
    poloidal_mode -->|"-0.5"| island_width
    magnetic_shear -->|"-0.5"| island_width
    reconnected_field -->|"0.5"| island_width
    major_radius -->|"0.5"| island_width
    minor_radius -->|"0.5"| island_width
    rotational_transform -->|"-0.5"| island_width
    poloidal_mode -->|"-0.5"| island_width
    magnetic_shear -->|"-0.5"| island_width
    island_width -->|"1"| island_overlap
    toroidal_mode -->|"1"| island_overlap
    safety_factor -->|"1"| island_overlap
    magnetic_shear -->|"1"| island_overlap
    minor_radius -->|"-1"| island_overlap
    vacuum_perturbation -->|"1"| reconnected_field
    poloidal_mode -->|"1"| reconnected_field
    slip_frequency["frequency of the field in the frame of the electrons"]:::input
    slip_frequency -->|"-1"| reconnected_field
    layer_time -->|"-1"| reconnected_field
    alfven_time -->|"0.3333"| layer_time
    resistive_time -->|"0.8333"| layer_time
    viscous_time -->|"-0.1667"| layer_time
    toroidal_mode -->|"-0.3333"| layer_time
    magnetic_shear -->|"-0.3333"| layer_time
    major_radius -->|"0.5"| flattening_width
    minor_radius -->|"0.5"| flattening_width
    toroidal_mode -->|"-0.5"| flattening_width
    magnetic_shear -->|"-0.5"| flattening_width
    conduction_ratio["parallel over perpendicular heat diffusivity"]:::input
    conduction_ratio -->|"-0.25"| flattening_width
    flattening_width -->|"1"| ntm_beta_threshold
    tearing_stability["minus normalised jump of the logarithmic derivative"]:::input
    tearing_stability -->|"1"| ntm_beta_threshold
    aspect_ratio -->|"0.5"| ntm_beta_threshold
    length_ratio["length of the safety factor over that of the pressure"]:::input
    length_ratio -->|"-1"| ntm_beta_threshold
    minor_radius -->|"-1"| ntm_beta_threshold
    alfven_time -->|"1"| sawtooth_crash_time
    major_radius -->|"2"| sawtooth_period
    electron_temperature -->|"1.5"| sawtooth_period
    effective_charge["effective ion charge"]:::input
    effective_charge -->|"-1"| sawtooth_period
    minor_radius -->|"1"| inversion_radius
    safety_factor -->|"-1"| inversion_radius
    density -->|"0.58"| error_field_threshold
    magnetic_field -->|"-1.13"| error_field_threshold
    major_radius -->|"0.1"| error_field_threshold
    beta_normalized -->|"-0.2"| error_field_threshold
    internal_inductance -->|"0.2"| error_field_threshold
    density -->|"1.07"| error_field_threshold_n2
    magnetic_field -->|"-1.52"| error_field_threshold_n2
    major_radius -->|"1.46"| error_field_threshold_n2
    beta_normalized -->|"0.36"| error_field_threshold_n2
    internal_inductance -->|"-0.36"| error_field_threshold_n2
    aspect_ratio -->|"0"| edge_overlap_threshold
    coil_misplacement["displacement or tilt of a coil"]:::input
    coil_misplacement -->|"1"| vacuum_perturbation
    coil_distance["distance of coils and plasma edge"]:::input
    coil_distance -->|"-1"| vacuum_perturbation
    lundquist_number -->|"-0.71"| interchange_amplitude
    fast_pressure_ratio["alpha pressure over thermal pressure"]:::input
    fast_pressure_ratio -->|"1"| fishbone_ratio
    fishbone_threshold -->|"-1"| fishbone_ratio
    inversion_radius -->|"2"| core_resistive_time
    resistivity -->|"-1"| core_resistive_time
    sawtooth_period -->|"1"| sawtooth_period_ratio
    core_resistive_time -->|"-1"| sawtooth_period_ratio
    sawtooth_period_ratio -->|"-0.444"| sawtooth_beta_limit
    minor_radius -->|"1"| coil_build_tolerance
    crossover_field_error["normal field error at which coil and plasma break the symmetry equally"]:::input
    crossover_field_error -->|"0.77"| coil_build_tolerance
    minor_radius -->|"1"| thermal_quench_time
    elongation -->|"1"| current_quench_time
    minor_radius -->|"2"| current_quench_time
    halo_fraction["largest halo current over plasma current"]:::input
    halo_fraction -->|"-1"| halo_peaking
    plasma_current -->|"2"| disruption_force
    plasma_current -->|"1"| sideways_force
    magnetic_field -->|"1"| sideways_force
    minor_radius -->|"1"| sideways_force
    poloidal_field -->|"1"| disruptive_mode_field
    density -->|"1"| runaway_critical_field
    coulomb_logarithm["Coulomb logarithm"]:::input
    coulomb_logarithm -->|"1"| runaway_critical_field
    plasma_current -->|"1"| runaway_log_gain
    plasma_current -->|"1"| runaway_log_gain
    thermal_quench_time -->|"-3.4"| runaway_seed
    minor_radius -->|"2"| runaway_loss_time
    safety_factor -->|"-1"| runaway_loss_time
    major_radius -->|"-1"| runaway_loss_time
    field_perturbation -->|"-2"| runaway_loss_time
    runaway_energy -->|"1"| runaway_orbit_shift
    safety_factor -->|"1"| runaway_orbit_shift
    magnetic_field -->|"-1"| runaway_orbit_shift
    coulomb_logarithm -->|"1"| runaway_energy
    effective_charge -->|"0.0833"| runaway_energy
```

## Quantities

| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |
|---|---|---|---|---|---|---|
| ion sound speed | \(c_s\) | m s^-1 | \(2.00\cdot10^{5}\) to \(3.00\cdot10^{6}\) | \(2.00\cdot10^{5}\) to \(3.00\cdot10^{6}\) | - |  |
| major radius over Alfven speed | \(\tau_A\) | s | \(5.00\cdot10^{-8}\) to \(1.00\cdot10^{-6}\) | \(1.00\cdot10^{-7}\) to \(3.00\cdot10^{-6}\) | - |  |
| major radius over sound speed | \(\tau_s\) | s | \(1.00\cdot10^{-6}\) to \(1.00\cdot10^{-5}\) | \(2.00\cdot10^{-6}\) to \(2.00\cdot10^{-5}\) | - |  |
| resistive diffusion time of the minor radius | \(\tau_R\) | s | \(0.1\) to \(5000\) | \(0.05\) to \(2000\) | - |  |
| decay time of the slowest current mode | \(\tau_{cr}\) | s | \(0.02\) to \(900\) | \(0.01\) to \(400\) | 20 % | motional Stark effect after a change of current drive |
| resistive time over Alfven time | \(S\) | 1 | \(1.00\cdot10^{6}\) to \(1.00\cdot10^{11}\) | \(1.00\cdot10^{6}\) to \(1.00\cdot10^{11}\) | - |  |
| effective perpendicular kinematic viscosity | \(\nu\) | m^2 s^-1 | \(0.1\) to \(5\) | \(0.1\) to \(5\) | factor 2 | relaxation of the rotation |
| momentum confinement time | \(\tau_V\) | s | \(5.00\cdot10^{-3}\) to \(5\) | \(1.00\cdot10^{-3}\) to \(1\) | factor 2 | decay of the rotation |
| viscosity over magnetic diffusivity | \(P_m\) | 1 | \(1\) to \(1.00\cdot10^{4}\) | \(1\) to \(1.00\cdot10^{4}\) | - |  |
| average pressure over poloidal magnetic pressure | \(\beta_p\) | 1 | \(0.1\) to \(3\) | - | 20 % | diamagnetic loop, reconstruction |
| normalised beta, percent m T/MA | \(\beta_N\) | 1 | \(0.5\) to \(5\) | - | 20 % | diamagnetic loop, reconstruction |
| normalised internal inductance | \(l_i\) | 1 | \(0.5\) to \(1.5\) | - | 5 % | reconstruction |
| edge over axis safety factor | \(q_a/q_0\) | 1 | \(2\) to \(8\) | - | 20 % | reconstruction with motional Stark effect |
| Shafranov shift of the axis | \(\Delta_0\) | m | \(0.01\) to \(0.6\) | \(5.00\cdot10^{-3}\) to \(0.3\) | 5 % | soft X-ray tomography |
| Shafranov shift over minor radius | \(\Delta_0/a\) | 1 | \(0.03\) to \(0.5\) | \(0.01\) to \(0.5\) | 20 % | soft X-ray tomography |
| vertical field that holds the plasma ring | \(B_v\) | T | \(0.02\) to \(1.5\) | - | 1 % | coil currents |
| energy of the poloidal field inside the plasma | \(W_p\) | MJ | \(0.01\) to \(600\) | - | 5 % | reconstruction |
| change of the edge transform by a toroidal current | \(\Delta\iota\) | 1 | \(0.05\) to \(1\) | \(1.00\cdot10^{-3}\) to \(0.3\) | 20 % | reconstruction |
| collision number of the ideal closure | \(X\) | 1 | \(300\) to \(3.00\cdot10^{6}\) | \(100\) to \(1.00\cdot10^{6}\) | - |  |
| ion gyroradius over minor radius in the ideal ordering | \(Y\) | 1 | \(1.00\cdot10^{-3}\) to \(0.03\) | \(1.00\cdot10^{-3}\) to \(0.03\) | - |  |
| resistive number of the ideal ordering | \(Y^2/X\) | 1 | \(1.00\cdot10^{-13}\) to \(1.00\cdot10^{-7}\) | \(1.00\cdot10^{-13}\) to \(1.00\cdot10^{-7}\) | - |  |
| divergence of the velocity | \(\nabla\cdot v\) | s^-1 | - | - | - |  |
| change of the pressure along the motion | \(dp/dt\) | Pa s^-1 | - | - | - |  |
| largest stable -d ln p/d ln r with closed field lines | \(\alpha_{int}\) | 1 | \(1.5\) to \(3.6\) | - | - |  |
| largest plasma current for the external kink | \(I_{max}\) | MA | \(0.2\) to \(35\) | - | 1 % | disruption when the edge safety factor falls to 2 |
| largest stable pressure gradient | \(|dp/dr|_{max}\) | Pa m^-1 | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{7}\) | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{7}\) | - |  |
| largest stable beta | \(\beta_{max}\) | 1 | \(0.01\) to \(0.4\) | \(0.02\) to \(0.06\) | 20 % | diamagnetic loop at the onset of the mode |
| beta at which the shift reaches half the minor radius | \(\beta_{eq}\) | 1 | \(0.02\) to \(0.4\) | \(0.02\) to \(0.15\) | - |  |
| largest controllable elongation | \(\kappa_{max}\) | 1 | \(1.5\) to \(2.8\) | - | 5 % | loss of vertical control |
| field decay index over its critical value | \(n/n_c\) | 1 | \(0.2\) to \(2\) | - | 20 % | reconstruction and wall model |
| minor radius times jump of the logarithmic derivative, positive if unstable | \(\Delta^\prime a\) | 1 | \(0.1\) to \(20\) | - | factor 10 | equilibrium reconstruction |
| beta over the limit without wall | \(\beta/\beta_{nw}\) | 1 | \(0.2\) to \(0.95\) | - | 20 % | amplification of a slowly rotating field |
| position between the limits without and with ideal wall | \(C_\beta\) | 1 | \(0.05\) to \(0.95\) | - | 20 % | reconstruction and stability code |
| resistive time of the wall | \(\tau_w\) | s | \(2.00\cdot10^{-3}\) to \(0.5\) | \(2.00\cdot10^{-3}\) to \(0.5\) | 5 % | decay of vacuum fields |
| growth rate of the resistive wall mode | \(\gamma_{RWM}\) | s^-1 | \(1\) to \(5000\) | - | 20 % | magnetic probes |
| growth rate of the vertical instability | \(\gamma_z\) | s^-1 | \(2\) to \(2000\) | - | 5 % | release of the feedback |
| rotation times Alfven time needed to stabilise the wall mode | \(\Omega_c\tau_A\) | 1 | \(2.00\cdot10^{-3}\) to \(0.03\) | - | 20 % | braking by fields or balanced beams |
| poloidal mode number | \(m\) | 1 | \(1\) to \(12\) | \(1\) to \(12\) | - |  |
| toroidal mode number | \(n\) | 1 | \(1\) to \(4\) | \(1\) to \(10\) | - |  |
| linear growth rate of a tearing mode | \(\gamma_t\) | s^-1 | \(1\) to \(1000\) | \(1\) to \(1000\) | 20 % | magnetic probes |
| growth rate of the resistive internal kink | \(\gamma_k\) | s^-1 | \(100\) to \(1.00\cdot10^{4}\) | \(100\) to \(1.00\cdot10^{4}\) | factor 2 | soft X-ray |
| full width of a magnetic island | \(w\) | m | \(2.00\cdot10^{-3}\) to \(0.2\) | \(2.00\cdot10^{-3}\) to \(0.2\) | 20 % | flat temperature, magnetic probes, electron beam in vacuum |
| island width over distance of the resonances | \(\sigma_C\) | 1 | \(0.1\) to \(3\) | \(0.05\) to \(2\) | - |  |
| resonant radial field over B that is reconnected | \(b_r/B\) | 1 | \(1.00\cdot10^{-6}\) to \(1.00\cdot10^{-3}\) | \(1.00\cdot10^{-6}\) to \(1.00\cdot10^{-3}\) | factor 2 | inferred from the island width |
| frequency of the field in the frame of the electrons | \(\omega\) | rad s^-1 | \(100\) to \(2.00\cdot10^{5}\) | \(100\) to \(1.00\cdot10^{5}\) | 20 % | charge exchange spectroscopy and diamagnetic terms |
| reconnection time of the visco-resistive layer | \(\tau_l\) | s | \(1.00\cdot10^{-4}\) to \(1\) | \(1.00\cdot10^{-4}\) to \(1\) | - |  |
| parallel over perpendicular heat diffusivity | \(\chi_\parallel/\chi_\perp\) | 1 | \(1.00\cdot10^{7}\) to \(1.00\cdot10^{11}\) | \(1.00\cdot10^{6}\) to \(1.00\cdot10^{10}\) | - |  |
| island width at which parallel conduction flattens the temperature | \(w_d\) | m | \(2.00\cdot10^{-3}\) to \(0.03\) | \(2.00\cdot10^{-3}\) to \(0.04\) | factor 2 | modulated heating across the island |
| minus normalised jump of the logarithmic derivative | \(-r\Delta^\prime\) | 1 | \(0.5\) to \(6\) | - | factor 10 | equilibrium reconstruction |
| length of the safety factor over that of the pressure | \(L_q/L_p\) | 1 | \(0.5\) to \(2\) | - | 20 % | profiles |
| poloidal beta below which the neoclassical mode decays | \(\beta_{p,m}\) | 1 | \(0.1\) to \(1.5\) | - | 20 % | slow reduction of the heating power |
| ion poloidal gyroradius over minor radius | \(\rho_{\theta*}\) | 1 | \(0.01\) to \(0.1\) | - | - |  |
| duration of the temperature crash | \(\tau_{cr}\) | s | \(2.00\cdot10^{-5}\) to \(3.00\cdot10^{-4}\) | \(1.00\cdot10^{-5}\) to \(1.00\cdot10^{-4}\) | 5 % | soft X-ray, cyclotron emission |
| time between sawtooth crashes | \(\tau_{st}\) | s | \(2.00\cdot10^{-3}\) to \(100\) | \(1.00\cdot10^{-3}\) to \(0.1\) | 1 % | soft X-ray, cyclotron emission |
| radius of the sawtooth inversion | \(r_i\) | m | \(0.03\) to \(1.2\) | - | 5 % | soft X-ray |
| n = 1 overlap field over B at the onset of a locked mode | \(\delta_1\) | 1 | \(3.00\cdot10^{-5}\) to \(1.00\cdot10^{-3}\) | - | 5 % | slow ramp of coil currents |
| n = 2 overlap field over B at the onset of a locked mode | \(\delta_2\) | 1 | \(1.00\cdot10^{-4}\) to \(3.00\cdot10^{-3}\) | - | 5 % | slow ramp of coil currents |
| edge overlap field over B at the suppression of edge localised modes | \(\delta_e\) | 1 | \(1.00\cdot10^{-4}\) to \(1.50\cdot10^{-3}\) | - | 5 % | ramp of coil currents |
| displacement or tilt of a coil | \(\delta x\) | m | \(5.00\cdot10^{-4}\) to \(0.01\) | \(5.00\cdot10^{-4}\) to \(0.01\) | 1 % | metrology |
| distance of coils and plasma edge | \(d_c\) | m | \(0.3\) to \(3\) | \(0.2\) to \(2\) | 1 % | metrology |
| edge mode amplitude over B | \(b_\theta/B\) | 1 | - | \(1.00\cdot10^{-6}\) to \(1.00\cdot10^{-4}\) | 5 % | magnetic probes |
| alpha over thermal pressure at which fishbones start | \((p_\alpha/p)_c\) | 1 | \(0.03\) to \(0.3\) | - | - |  |
| alpha pressure over the fishbone threshold | \(R_{fb}\) | 1 | \(0.01\) to \(5\) | - | - |  |
| resistive diffusion time of the region inside q = 1 | \(\tau_{R1}\) | s | \(0.01\) to \(3000\) | - | - |  |
| sawtooth period over the resistive time inside q = 1 | \(\tau_{st}/\tau_{R1}\) | 1 | \(2.00\cdot10^{-3}\) to \(0.3\) | - | - |  |
| normalised beta at which a sawtooth crash starts a neoclassical tearing mode | \(\beta_{N,st}\) | 1 | \(1\) to \(5\) | - | 20 % | mode onset at a crash |
| normal field error at which coil and plasma break the symmetry equally | \(e_\times\) | 1 | - | \(1.00\cdot10^{-5}\) to \(0.01\) | - |  |
| standard deviation of the coil shape that doubles the symmetry error | \(\sigma_b\) | m | - | \(5.00\cdot10^{-4}\) to \(0.1\) | 1 % | metrology |
| duration of the fast loss of thermal energy | \(\tau_{TQ}\) | s | \(5.00\cdot10^{-5}\) to \(3.00\cdot10^{-3}\) | - | 20 % | cyclotron emission, soft X-ray |
| linear decay time of the current | \(\tau_{CQ}\) | s | \(1.00\cdot10^{-3}\) to \(0.2\) | - | 1 % | Rogowski coil, 80 to 20 % of the current |
| resistivity after the thermal quench | \(\eta_{CQ}\) | ohm m | \(3.00\cdot10^{-6}\) to \(1.00\cdot10^{-3}\) | - | factor 2 | voltage and current |
| largest halo current over plasma current | \(F_h\) | 1 | \(0.05\) to \(0.6\) | - | 20 % | current shunts in the wall |
| toroidal peaking of the halo current | \(TPF\) | 1 | \(1\) to \(4\) | - | 20 % | current shunts in the wall |
| vertical force on the vessel | \(F_v\) | N | \(1.00\cdot10^{5}\) to \(1.20\cdot10^{8}\) | - | 20 % | displacement of the vessel |
| horizontal force on the vessel | \(F_x\) | N | \(1.00\cdot10^{4}\) to \(5.00\cdot10^{7}\) | - | 20 % | displacement of the vessel |
| amplitude of a locked mode that starts the thermal quench | \(B_{ML}\) | T | \(5.00\cdot10^{-4}\) to \(0.01\) | - | 5 % | saddle coils |
| electric field below which no runaway electrons exist | \(E_c\) | V m^-1 | \(5.00\cdot10^{-3}\) to \(5\) | - | factor 2 | loop voltage at the onset |
| logarithm of the avalanche gain | \(\ln G\) | 1 | \(0.5\) to \(50\) | \(0\) to \(14\) | - |  |
| share of the electrons that run away in the thermal quench | \(n_{seed}/n_e\) | 1 | \(1.00\cdot10^{-15}\) to \(0.01\) | - | - |  |
| loss time of relativistic electrons in a stochastic field | \(\tau_{st}\) | s | \(1.00\cdot10^{-6}\) to \(0.1\) | - | - |  |
| mean energy of an avalanche of runaway electrons | \(W_r\) | MeV | \(5\) to \(30\) | \(1\) to \(30\) | 20 % | hard X-ray and gamma-ray spectra, synchrotron radiation |
| shift of the orbit of a relativistic electron from its flux surface | \(\delta_r\) | m | \(1.00\cdot10^{-3}\) to \(0.3\) | \(1.00\cdot10^{-3}\) to \(0.1\) | factor 2 | position of synchrotron light |
| poloidal flux of the coils at the axis over 2 pi R | \(\chi_0/R\) | T m | - | \(0.02\) to \(0.6\) | 1 % | mutual inductance of the coils and the axis |

## Relations

| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |
|---|---|---|---|---|---|---|
| Alfven speed | \(v_A= \frac{\,B}{\,{n}^{0.5}\,{M}^{0.5}\,{m_p}^{0.5}\,{\mu_0}^{0.5}}\) | definition | definition | exact | ion charge 1 | nothing: definition |
| adiabatic sound speed | \(c_s= \frac{1.291\,{p}^{0.5}}{\,{n}^{0.5}\,{M}^{0.5}\,{m_p}^{0.5}}\) | definition | definition | factor 2 | adiabatic index 5/3, collisional closure, not valid in fusion plasmas | theory: parallel motion is kinetic, sound is Landau damped at equal temperatures |
| Alfven time | \(\tau_A= \frac{\,R}{\,v_A}\) | definition | definition | exact |  | nothing: definition |
| sound time | \(\tau_s= \frac{\,R}{\,c_s}\) | definition | definition | exact |  | nothing: definition |
| resistive diffusion time | \(\tau_R= \frac{\,\mu_0\,{a}^{2}}{\,\eta}\) | definition | definition | exact | uniform resistivity | nothing: definition |
| slowest diffusion mode of a cylinder, first zero of J0 squared | \(\tau_{cr}= 0.1729\,\tau_R\) | causal | derived, common knowledge, [Fischer 2019](https://doi.org/10.1088/1741-4326/ab0b65) | factor 2 | uniform neoclassical resistivity, circular cylinder | inputs: effective charge and temperature profile |
| Lundquist number | \(S= \frac{\,\tau_R}{\,\tau_A}\) | definition | definition | exact | with the major radius in the Alfven time, other definitions differ by factors of A | nothing: definition |
| viscous diffusion time | \(\tau_V= \frac{\,{a}^{2}}{\,\nu}\) | definition | definition | factor 2 | diffusive momentum transport without pinch | experiment: residual stress and pinch are not separated |
| momentum follows heat, turbulent Prandtl number near 1 (tokamak) | \(\nu= \,\chi\) | correlation | empirical, [Peeters 2011](https://doi.org/10.1088/0029-5515/51/9/094027) | factor 2 |  | experiment: torque and pinch uncertain |
| magnetic Prandtl number | \(P_m= \frac{\,\mu_0\,\nu}{\,\eta}\) | definition | definition | exact | with the turbulent viscosity | nothing: definition |
| definition of beta | \(\beta= \frac{2\,\mu_0\,p}{\,{B}^{2}}\) | definition | definition | exact | pressure averaged over the volume | nothing: definition |
| pressure over the mean poloidal field pressure (tokamak) | \(\beta_p= \frac{2\,\mu_0\,p}{\,{B_\theta}^{2}}\) | definition | definition | exact |  | nothing: definition |
| poloidal beta from beta (tokamak) | \(\beta_p= \,\beta\,{q}^{2}\,{A}^{2}\) | definition | derived, common knowledge | 20 % | circular cylinder, edge safety factor without shaping | theory: shaping changes the poloidal field |
| normalised beta (tokamak) | \(\beta_N= \frac{100\,\beta\,a\,B}{\,I_p}\) | definition | definition | exact |  | nothing: definition |
| normalised and poloidal beta (tokamak) | \(\beta_N= \frac{20\,\beta_p}{\,A\,q}\) | definition | derived, common knowledge | 20 % | circular cylinder | theory: shaping |
| inverse transform (stellarator) | \(q= \frac{1}{\,\iota}\) | definition | definition | exact |  | nothing: definition |
| inverse transform at low shear (stellarator) | \(q_c= \frac{1}{\,\iota}\) | constraint | assumed, common knowledge | 20 % | change of the transform over the radius below 20 percent | nothing: an equilibrium solver replaces it |
| mean field of the current around an ellipse (tokamak) | `mu0 I/(2 pi a sqrt((1+k^2)/2))` | constraint | derived, common knowledge | 20 % | average over the surface, local power law at elongation 1.7. The outer midplane lies 10 to 20 percent higher | nothing: an equilibrium solver replaces it |
| safety factor of a circular cylinder (tokamak) | \(q= \frac{6.283\,{a}^{2}\,B}{\,R\,I_p\,\mu_0}\) | constraint | derived, common knowledge | 20 % | circular cross section, large aspect ratio | theory: toroidicity and shape enter, inputs: none |
| safety factor at 95 % flux with shape (tokamak) | `5 a^2 B/(R I) (1+k^2(1+2 d^2-1.2 d^3))/2 (1.17-0.65/A)/(1-1/A^2)^2, I in MA` | constraint | empirical, common knowledge | 5 % | fit to equilibria with separatrix, usual aspect ratio. Local power law at elongation 1.7, triangularity 0.33, aspect ratio 3.1 | nothing: an equilibrium solver replaces it |
| transform added by the bootstrap current | \(\Delta\iota= \frac{0.1592\,\mu_0\,R\,I_{bs}}{\,{a}^{2}\,B}\) | causal | derived, [Geiger 2010](https://doi.org/10.1002/ctpp.200900028) | 5 % | circular cylinder, current inside the surface | inputs: bootstrap current to 20 % or worse |
| inductance of the current profile j0 (1-r^2/a^2)^nu (tokamak) | `ln(1.65+0.89 nu), nu = qa/q0-1` | constraint | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | one-parameter current profile, exact values 1/2 for nu = 0 and 11/12 for nu = 1. Local power law at safety factor ratio 3 | inputs: shape of the current profile |
| energy of the poloidal field in the plasma (tokamak) | \(W_p= 0.25\,\mu_0\,R\,l_i\,{I_p}^{2}\) | definition | derived, common knowledge | 5 % | large aspect ratio | nothing: definition of the inductance |
| radial force balance of the ring (tokamak) | `mu0 I/(4 pi R) (ln(8 A)+bp+li/2-3/2)` | constraint | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 5 % | slender circular ring. Local power law at beta poloidal 0.7, internal inductance 0.85, aspect ratio 3.1 | nothing: free-boundary equilibria replace it |
| Shafranov shift at low beta (tokamak) | `a^2/(2 R) (bp+li/2)` | causal | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | uniform current and parabolic pressure, shift well below a/2. Local power law at beta poloidal 0.7, internal inductance 0.85 | inputs: pressure and current profile. **Disagreement:** at the equilibrium limit bp = A it gives a/2, the high-beta solution a/3 |
| shift over minor radius from beta (tokamak) | \(\Delta_0/a= 0.5\,\beta\,{q}^{2}\,A\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | poloidal beta well above li/2 | inputs: profiles |
| shift of a classical stellarator (stellarator) | \(\Delta_0/a= \frac{0.5\,\beta\,A}{\,{\iota}^{2}}\) | causal | derived, [Loizu 2017](https://doi.org/10.1017/S0022377817000861), [Loizu 2017](https://doi.org/10.1017/S0022377817000861) | factor 2 | classical l = 2 stellarator without net current, small shear, Pfirsch-Schlueter current not reduced | theory: the geometry changes the parallel current, equilibria are needed. **Disagreement:** optimised configurations shift less, W7-AS by a factor 2 |
| shift of a partly optimised stellarator (stellarator) | \(\Delta_0/a= \frac{0.25\,\beta\,A}{\,{\iota}^{2}}\) | causal | empirical, [Weller 2003](https://doi.org/10.1088/0741-3335/45/12a/019) | 20 % | \(\beta\) \(2.00\cdot10^{-3}\) to \(0.034\), W7-AS, parallel current reduced by optimisation | inputs: pressure profile and bootstrap current |
| collision number, must be far below 1 for the ideal closure | \(X= \frac{9.20\cdot10^{23}\,{T_e}^{2}}{\,n\,a}\) | definition | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | deuterium, Coulomb logarithm 19, equal temperatures | nothing: the condition fails by orders of magnitude |
| gyroradius condition of the ideal closure | \(Y= \frac{2.30\cdot10^{8}\,{\beta}^{0.5}}{\,{n}^{0.5}\,a}\) | definition | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | deuterium | nothing: satisfied, fails in edge barriers and in resonant layers |
| resistivity condition of the ideal closure | \(Y^2/X= \frac{5.75\cdot10^{-8}\,\beta}{\,a\,{T_e}^{2}}\) | definition | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | deuterium | nothing: satisfied away from resonant surfaces |
| pressure changes only by compression | \(dp/dt\propto \,p\,\nabla\cdot v\) | causal | derived, [Freidberg 1982](https://doi.org/10.1103/RevModPhys.54.801), [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046), [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | factor 2 | vanishes without compression, where the adiabatic law and infinite parallel conduction agree if field lines are not closed | theory: with compression the adiabatic index has no meaning in a collisionless plasma. **Disagreement:** collisionless and ideal results differ for modes of closed field lines |
| interchange limit, ideal closure (tokamak) | `20/(6+5 b), b = 2 mu0 p/B_theta^2, local exponent at b = 0.5` | causal | proven, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | m = 0 mode of a Z pinch, model case of closed field lines. Local power law at beta poloidal 0.5 | theory: collisional closure |
| interchange limit, collisionless closure (tokamak) | `(14+5 b)/(4 (1+b)), b = 2 mu0 p/B_theta^2, local exponent at b = 0.5` | causal | proven, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | m = 0 mode of a Z pinch, double adiabatic and kinetic energy are equal here. Local power law at beta poloidal 0.5 | nothing: static isotropic equilibrium, small gyroradius |
| external kink m = n = 1 (tokamak) | \(I_{max}= \frac{6.283\,{a}^{2}\,B}{\,R\,\mu_0}\) | causal | proven, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 5 % | cylinder, no wall, edge safety factor 1 | nothing: rarely reached, the m = 2 mode comes first |
| external kink m = 2 at edge safety factor 2 (tokamak) | \(I_{max}= \frac{3.142\,{a}^{2}\,B\,{\kappa}^{1.5}}{\,R\,\mu_0}\) | causal | empirical, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | \(\kappa\) \(1\) to \(2\), exponent of the elongation is that of (1+k^2)/2 near 1.7, coefficient of a circle | experiment: resistive wall and feedback allow operation slightly below 2 |
| local interchange in a cylinder | \(|dp/dr|_{max}= \frac{0.125\,{B}^{2}\,{s}^{2}}{\,\mu_0\,a}\) | causal | proven, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046), [Sakakibara 2008](https://doi.org/10.1088/0741-3335/50/12/124014), [Weller 2003](https://doi.org/10.1088/0741-3335/45/12a/019) | factor 2 | cylinder with axial field, necessary condition | theory: toroidal curvature reverses the sign for safety factor above 1. **Disagreement:** violation gives slowly growing modes and mostly no loss of confinement |
| local interchange in a torus (tokamak) | `Suydam gradient over 1-q^2, no limit for q above 1, local exponent of q at q = 0.9` | causal | derived, [Freidberg 1982](https://doi.org/10.1103/RevModPhys.54.801) | factor 2 | circular surfaces, low beta, large aspect ratio, necessary condition. Local power law at safety factor 0.9 | theory: only the axis region with q below 1 is limited |
| ideal ballooning, optimised profiles (tokamak) | \(\beta_{max}= \frac{0.044\,I_p}{\,a\,B}\) | causal | simulated, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | infinite toroidal mode number, first stability region, profiles optimised | inputs: pressure profile |
| ballooning limit of the s-alpha model (tokamak) | \(\beta_{max}= \frac{0.06\,I_p}{\,a\,B}\) | causal | derived, common knowledge | factor 2 | critical alpha 0.6 times shear, safety factor 1 in the core, optimum at edge safety factor 4 | theory: circular shifted surfaces, shape and well neglected. **Disagreement:** 37 % above the numerical optimum 0.044 |
| ideal kink without wall (tokamak) | \(\beta_{max}= \frac{0.028\,I_p}{\,a\,B}\) | causal | simulated, [Chu 2010](https://doi.org/10.1088/0741-3335/52/12/123001), [Sauter 1997](https://doi.org/10.1063/1.872270) against, [Chu 2010](https://doi.org/10.1088/0741-3335/52/12/123001) | 20 % | \(q\) \(2\) to \(7\), edge safety factor above 2, monotonic current profiles, aspect ratio near 3 | inputs: current and pressure profile change the coefficient by a factor 2. **Disagreement:** experiments exceed it with a wall and rotation, long pulses stay below it because of islands |
| ideal kink without wall, peaked current (tokamak) | \(\beta_{max}= \frac{0.04\,I_p\,l_i}{\,a\,B}\) | causal | simulated, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | \(l_i\) \(0.5\) to \(1.3\), inverse aspect ratio near 1/3, no wall | inputs: profiles near the edge |
| equilibrium limit of a tokamak at fixed current (tokamak) | \(\beta_{eq}= \frac{1}{\,A\,{q}^{2}}\) | causal | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | 20 % | circular, fixed current, a separatrix enters from the inside | nothing: flux conservation removes the limit |
| equilibrium limit of a classical stellarator (stellarator) | \(\beta_{eq}= \frac{\,{\iota}^{2}}{\,A}\) | causal | derived, [Weller 2009](https://doi.org/10.1088/0029-5515/49/6/065016) against, [Loizu 2017](https://doi.org/10.1017/S0022377817000861), [Suzuki 2020](https://doi.org/10.1063/5.0015106) | factor 2 | low shear, no net current, shift linear in beta | theory: loss of surfaces is gradual, no theorem for its onset. **Disagreement:** LHD reached 5 % above this estimate with a shift of only a/3, a fixed transform profile gives values about 6 times higher |
| equilibrium limit of a partly optimised stellarator (stellarator) | \(\beta_{eq}= \frac{2\,{\iota}^{2}}{\,A}\) | causal | derived, [Weller 2009](https://doi.org/10.1088/0029-5515/49/6/065016), [Weller 2003](https://doi.org/10.1088/0741-3335/45/12a/019) | factor 2 | shift reduced by a factor 2, low shear | theory: transport in the stochastic edge sets the limit |
| beta reached before confinement degrades, constant (stellarator) | \(\beta_{max}= 0.05\) | causal | empirical, [Sakakibara 2008](https://doi.org/10.1088/0741-3335/50/12/124014), [Zhou 2024](https://doi.org/10.1103/physrevlett.133.135102), [Ramasamy 2024](https://doi.org/10.1088/1741-4326/ad56a1) | factor 2 | LHD reached 5 %, W7-X was designed for 5 % | experiment: W7-X has not reached its design beta, heating power limits the data. **Disagreement:** linear limits are crossed without collapse |
| elongation with feedback, constant (tokamak) | \(\kappa_{max}= 1.8\) | causal | empirical, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046), [Sweeney 2020](https://doi.org/10.1017/S0022377820001129) | 20 % | aspect ratio near 3, conducting wall and feedback | theory: depends on wall, coils and power supply of each device. **Disagreement:** published fits against aspect ratio differ widely |
| amplification of a field near the ideal limit (tokamak) | `b_vac/(1-x), x = beta/beta_nowall, local exponent of x is x/(1-x)` | causal | derived, [Liu 2021](https://doi.org/10.1088/1741-4326/ac263a), [King 2015](https://doi.org/10.1063/1.4923017), [Turnbull 2013](https://doi.org/10.1063/1.4805087), [Piovesan 2016](https://doi.org/10.1088/0741-3335/59/1/014027) | factor 2 | one dominant kink, below the limit without wall, non-resonant part. Local power law at nowall fraction 0.5 | inputs: distance to the limit, theory: damping by kinetic resonances near it. **Disagreement:** ideal response fails close to the limit |
| resistive wall mode without rotation (tokamak) | `c/((1-c) tau_w), local exponent 1/(1-c), here at c = 0.5` | causal | derived, [Freidberg 2014](https://doi.org/10.1017/CBO9780511795046) | factor 2 | thin wall, energies linear in beta, no rotation and no kinetic damping. Local power law at wall fraction 0.5 | theory: damping by particle resonances decides, inputs: rotation profile. **Disagreement:** observed stability above the limit without wall at rotation below 1 % of the Alfven frequency |
| rotation that stabilises the wall mode, constant (tokamak) | \(\Omega_c\tau_A= 0.01\) | causal | empirical, [Chu 2010](https://doi.org/10.1088/0741-3335/52/12/123001) against | factor 10 | between a few per mille and a few per cent | theory: kinetic resonances, experiment: braking fields act on the mode itself. **Disagreement:** braking by fields gives a few per cent, balanced beams below 1 % |
| vertical instability on the wall time (tokamak) | `x/((1-x) tau_w), x = n/n_c below 1, local exponent of x here at 0.5` | causal | derived, [Sweeney 2020](https://doi.org/10.1017/S0022377820001129), [Krebs 2020](https://doi.org/10.1063/1.5127664), [Hofmann 1997](https://doi.org/10.1088/0029-5515/37/5/i10), [ArchMiller 2014](https://doi.org/10.1063/1.4878615) | factor 2 | one wall mode, passively stable on the Alfven time. Local power law at decay index ratio 0.5 | inputs: wall model |
| tearing mode with constant flux (tokamak) | \(\gamma_t= \frac{0.55\,{\Delta^\prime a}^{0.8}\,{n}^{0.4}\,{s}^{0.4}}{\,{\tau_R}^{0.6}\,{\tau_A}^{0.4}}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227), [Hoelzl 2021](https://doi.org/10.1088/1741-4326/abf99f) | factor 10 | linear phase, island far below the layer width, one fluid, no curvature | theory: layer thinner than the gyroradius, inputs: drive from second derivatives of profiles. **Disagreement:** experimental islands are born from other modes at widths beyond the linear phase |
| tearing mode with a viscous layer (tokamak) | \(\gamma_t= \frac{0.475\,\Delta^\prime a\,{n}^{0.3333}\,{s}^{0.3333}\,{\tau_V}^{0.1667}}{\,{\tau_R}^{0.8333}\,{\tau_A}^{0.3333}}\) | causal | derived, common knowledge | factor 10 | magnetic Prandtl number above 1 with turbulent viscosity | theory: turbulent viscosity inside a thin layer is an assumption |
| resistive internal kink at large drive | \(\gamma_k= \frac{\,{n}^{0.6667}\,{s}^{0.6667}}{\,{\tau_R}^{0.3333}\,{\tau_A}^{0.6667}}\) | causal | derived, [Hoelzl 2021](https://doi.org/10.1088/1741-4326/abf99f) | factor 10 | ideally marginal mode at safety factor 1, one fluid | theory: diamagnetic and ion scales exceed the layer width |
| width from the reconnected field (tokamak) | \(w= \frac{4\,{b_r/B}^{0.5}\,{R}^{0.5}\,{a}^{0.5}\,{q}^{0.5}}{\,{m}^{0.5}\,{s}^{0.5}}\) | definition | derived, [Pedersen 2016](https://doi.org/10.1038/ncomms13493) | 20 % | one harmonic, width below the shear length, minor radius stands for that of the resonance | inputs: reconnected field inside the plasma is not measured directly |
| width from the reconnected field with transform (stellarator) | \(w= \frac{4\,{b_r/B}^{0.5}\,{R}^{0.5}\,{a}^{0.5}}{\,{\iota}^{0.5}\,{m}^{0.5}\,{s}^{0.5}}\) | definition | derived, [Pedersen 2016](https://doi.org/10.1038/ncomms13493), [Narushima 2008](https://doi.org/10.1088/0029-5515/48/7/075010) | 20 % | modulus of the shear, diverges at low shear where the second derivative of the transform enters | inputs: plasma part of the resonant field |
| overlap of neighbouring islands (tokamak) | \(\sigma_C= \frac{\,w\,n\,q\,s}{\,a}\) | definition | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | chains m/n and (m+1)/n of equal width | inputs: widths with shielding |
| field that penetrates a rotating plasma | \(b_r/B= \frac{2\,\delta B_{vac}/B\,m}{\,\omega\,\tau_l}\) | causal | derived, common knowledge | factor 10 | product of frequency and layer time far above 1, no amplification, cylinder | theory: electron orbits and drifts change the layer, inputs: rotation at the resonance to better than the diamagnetic frequency. **Disagreement:** kinetic, two-fluid and one-fluid layers place the resonance at different rotation |
| visco-resistive layer time (tokamak) | \(\tau_l= \frac{2.104\,{\tau_A}^{0.3333}\,{\tau_R}^{0.8333}}{\,{\tau_V}^{0.1667}\,{n}^{0.3333}\,{s}^{0.3333}}\) | causal | derived, common knowledge | factor 10 | magnetic Prandtl number above 1, one fluid | theory: collisional fluid layer at low collisionality |
| transform change that moves a resonance by the island width (stellarator) | \(\Delta\iota= \frac{\,w\,s\,\iota}{\,a}\) | constraint | derived, common knowledge | 20 % | linear transform profile | inputs: bootstrap and driven current profile |
| balance of parallel and perpendicular conduction | \(w_d= \frac{0.77\,{R}^{0.5}\,{a}^{0.5}}{\,{n}^{0.5}\,{s}^{0.5}\,{\chi_\parallel/\chi_\perp}^{0.25}}\) | causal | derived, [Sweeney 2020](https://doi.org/10.1017/S0022377820001129) | factor 2 | collisional or limited parallel conduction, resonance at 0.6 of the minor radius | theory: parallel heat flux is not diffusive at long mean free path, inputs: turbulence changes near the island. **Disagreement:** heat diffusivity inside islands is far below that outside in several experiments |
| saturated neoclassical island (tokamak) | \(w= \frac{0.46\,a\,\beta_p\,L_q/L_p}{\,{A}^{0.5}\,-r\Delta^\prime}\) | causal | derived, [Sauter 1997](https://doi.org/10.1063/1.872270), [Loizu 2020](https://doi.org/10.1063/5.0009110) | factor 2 | island well above the threshold widths, poloidal beta local, resonance at 0.6 of the minor radius | inputs: stability index not measured, theory: bootstrap current inside the island |
| marginal poloidal beta (tokamak) | \(\beta_{p,m}= \frac{4.3\,w_d\,-r\Delta^\prime\,{A}^{0.5}}{\,L_q/L_p\,a}\) | causal | derived, [Sweeney 2020](https://doi.org/10.1017/S0022377820001129) | factor 2 | transport threshold only, one-parameter island equation | theory: transport, polarisation current and orbit width act at the same size, the sign of the polarisation term is open. **Disagreement:** theory gives stabilising or destabilising polarisation current, experiments fit 2 to 3 banana widths |
| onset follows the poloidal gyroradius (tokamak) | \(\beta_{p,m}\propto \,{\rho_{\theta*}}^{1.02}\) | correlation | empirical, [Poli 2002](https://doi.org/10.1103/PhysRevLett.88.075001), [Imada 2019](https://doi.org/10.1088/1741-4326/ab00ba), [Dudkovskaia 2021](https://doi.org/10.1088/1361-6587/abea2e) | factor 2 | ASDEX Upgrade, islands triggered by sawteeth | experiment: size of the seed island is not controlled |
| complete reconnection with a resistive sheet | \(\tau_{cr}= 0.2\,{\tau_A}^{0.5}\,{\tau_R}^{0.5}\) | causal | derived, [Zanini 2020](https://doi.org/10.1088/1741-4326/aba72b) against | factor 10 | one fluid, S below the plasmoid threshold 4e4, inversion radius 0.4 of the minor radius | theory: sheet thinner than the ion scales. **Disagreement:** in large tokamaks 10 to 100 times slower than the observed crash |
| fast reconnection independent of resistivity | \(\tau_{cr}= 200\,\tau_A\) | causal | empirical, [Huang 2010](https://doi.org/10.1063/1.3420208), [Zanini 2020](https://doi.org/10.1088/1741-4326/aba72b) | factor 10 | reconnection speed about 0.01 of the Alfven speed in the helical field | theory: electron pressure and inertia in the sheet, three-dimensional onset |
| period from resistive reheating (tokamak) | \(\tau_{st}= \frac{9.00\cdot10^{-3}\,{R}^{2}\,{T_e}^{1.5}}{\,Z_{eff}}\) | causal | simulated, common knowledge | factor 10 | no fast ions, no current drive near the inversion radius | theory: trigger depends on fast ions, shear and rotation. **Disagreement:** fast ions lengthen the period by large factors |
| inversion radius (tokamak) | \(r_i= \frac{\,a}{\,q}\) | correlation | empirical, common knowledge | 20 % | monotonic current profile, edge safety factor | inputs: current profile |
| regression over seven tokamaks (tokamak) | \(\delta_1= \frac{2.14\cdot10^{-15}\,{n}^{0.58}\,{R}^{0.1}\,{l_i}^{0.2}}{\,{B}^{1.13}\,{\beta_N}^{0.2}}\) | causal | empirical, [Logan 2020](https://doi.org/10.1088/1741-4326/ab94f8), [Buttery 2012](https://doi.org/10.1063/1.3694655) | factor 2 | \(n\) \(3.30\cdot10^{18}\) to \(3.90\cdot10^{20}\), major radius 0.56 to 2.94 m, field 0.3 to 7.6 T, line density, dominant overlap with ideal response, no rotation term | experiment: no data above 3 m major radius, theory: exponents differ between models. **Disagreement:** fitted size exponent 0.10, similarity with these exponents of density and field demands -0.25 |
| regression without H-mode (tokamak) | \(\delta_1= \frac{1.45\cdot10^{-16}\,{n}^{0.65}\,{R}^{0.17}\,{\beta_N}^{0.11}}{\,{B}^{1.17}\,{l_i}^{0.11}}\) | causal | empirical, [Logan 2020](https://doi.org/10.1088/1741-4326/ab94f8) | factor 2 | \(n\) \(3.30\cdot10^{18}\) to \(3.90\cdot10^{20}\), Ohmic and L-mode plasmas | experiment: no data above 3 m major radius, theory: exponents differ between models. **Disagreement:** the sign of the pressure exponent differs from the fit with H-mode |
| torque balance with a visco-resistive layer (tokamak) | \(\delta_1\propto \frac{\,{n}^{0.5833}\,{T_e}^{0.625}\,\omega}{\,{\tau_V}^{0.5833}\,{B}^{1.167}}\) | causal | derived, [Hu 2020](https://doi.org/10.1088/1741-4326/ab8b79), [Cole 2008](https://doi.org/10.1063/1.2838241) | factor 2 | one fluid, bifurcation at half of the natural rotation | inputs: viscosity and rotation at the resonance. **Disagreement:** with momentum confinement proportional to density the dependence on density vanishes, against experiment |
| regression over three tokamaks, n = 2 (tokamak) | \(\delta_2= \frac{2.04\cdot10^{-24}\,{n}^{1.07}\,{R}^{1.46}\,{\beta_N}^{0.36}}{\,{B}^{1.52}\,{l_i}^{0.36}}\) | causal | empirical, [Logan 2020](https://doi.org/10.1088/1741-4326/ab94f8), common knowledge against | factor 2 | Ohmic and L-mode, two of three devices of equal size | experiment: size varied only by COMPASS. **Disagreement:** fitted size exponent 1.46, similarity demands 0.24. In ITER this is a factor 5 |
| edge overlap that covers 95 % of the thresholds, constant (tokamak) | \(\delta_e= 7.40\cdot10^{-4}\) | causal | empirical, [Logan 2025](https://doi.org/10.1088/1741-4326/ade0cf) | factor 2 | only discharges that reached suppression, access conditions on density, rotation and safety factor come first | experiment: failures are not in the database, theory: position and width of the island at the pedestal top. **Disagreement:** JET has shown mitigation only |
| regression of the suppression threshold (tokamak) | \(\delta_e\propto \frac{\,{\beta_N}^{0.77}}{\,{n}^{0.22}\,{B}^{1.19}\,{l_i}^{0.77}}\) | correlation | empirical, [Logan 2025](https://doi.org/10.1088/1741-4326/ade0cf) against | factor 2 | pedestal density, no size exponent because the data do not constrain it | experiment: explained variance 20 % |
| resonant field of a misplaced coil | \(\delta B_{vac}/B= \frac{0.1\,\delta x}{\,d_c}\) | causal | assumed, common knowledge | factor 10 | one coil out of about ten, low mode numbers | nothing: Biot-Savart calculation with measured coil positions replaces it |
| edge modes of LHD against Lundquist number (stellarator) | \(b_\theta/B\propto \frac{1}{\,{S}^{0.71}}\) | correlation | empirical, [Sakakibara 2008](https://doi.org/10.1088/0741-3335/50/12/124014) | factor 2 | \(S\) \(1.00\cdot10^{5}\) to \(1.00\cdot10^{7}\), beta 2.5 to 3 %, envelope of the amplitudes | theory: nonlinear saturation |
| calculated for ITER at 15 MA (tokamak) | \((p_\alpha/p)_c= 0.084\) | causal | simulated, [Brochard 2020](https://doi.org/10.1088/1741-4326/ab9255), [Brochard 2024](https://doi.org/10.1103/PhysRevLett.132.075101) | factor 2 | geometric mean of 6 and 10 % of the total beta at a central safety factor of 0.95 and 0.9, converted to the thermal pressure | inputs: central safety factor and radius of q = 1 |
| resonance with the precession of trapped fast ions (tokamak) | \((p_\alpha/p)_c\propto \frac{\,q_c\,E_b}{\,Z_b\,B\,\epsilon\,R\,v_A\,\beta_0}\) | causal | derived, [Wu 1994](https://doi.org/10.1063/1.870485) | factor 10 | internal kink at marginal ideal stability, deeply trapped ions of one energy. beta_h,c = omega_d/(pi omega_A) at omega = omega_d/2 | theory: elongation, drift reversal, thermal ion drift and isotropic alpha particles change the number |
| alpha pressure over the threshold (tokamak) | \(R_{fb}= \frac{\,p_\alpha/p}{\,(p_\alpha/p)_c}\) | definition | definition | exact | above 1 the mode grows | nothing: definition |
| resistive diffusion time (tokamak) | \(\tau_{R1}= \frac{\,\mu_0\,{r_i}^{2}}{\,\eta}\) | definition | definition | exact | uniform resistivity | nothing: definition |
| long sawteeth with alpha particles (tokamak) | \(\tau_{st}= 0.036\,\tau_{R1}\) | correlation | simulated, [Chapman 2013](https://doi.org/10.1088/0029-5515/53/6/066001), [Campbell 1988](https://doi.org/10.1103/PhysRevLett.60.2148) | factor 10 | 40 s in ITER, predictions from 20 to 200 s | theory: free constants of the trigger model change the period by a factor of 5 |
| definition (tokamak) | \(\tau_{st}/\tau_{R1}= \frac{\,\tau_{st}}{\,\tau_{R1}}\) | definition | definition | exact |  | nothing: definition |
| long sawteeth start tearing modes at lower beta (tokamak) | \(\beta_{N,st}= \frac{0.525}{\,{\tau_{st}/\tau_{R1}}^{0.444}}\) | correlation | empirical, [Chapman 2013](https://doi.org/10.1088/0029-5515/53/6/066001) | 20 % | \(\tau_{st}/\tau_{R1}\) \(0.018\) to \(0.063\), ITER shape, power just above the H-mode threshold. Own line through two values of the published regression | experiment: shape, rotation and fast ions differ between the devices |
| regression of filament coils of 6182 configurations (stellarator) | \(\sigma_b= 4.29\,a\,{e_\times}^{0.77}\) | correlation | simulated, [Gil 2026](https://doi.org/10.48550/arXiv.2612.20126) | factor 2 | vacuum field, coils at the scale of ARIES-CS with a = 1.7 m, geometric scaling with the size | theory: vacuum, one family of coil errors. experiment: no built device tests the law. **Disagreement:** explained variance 0.92 for quasi-axisymmetric, 0.84 for quasi-helical and 0.65 for quasi-isodynamic plasmas |
| fast thermal quench, short end (tokamak) | \(\tau_{TQ}= 8.80\cdot10^{-5}\,a\) | causal | empirical, [Sweeney 2020](https://doi.org/10.1017/S0022377820001129), [Strauss 2021](https://doi.org/10.1063/5.0052795) against | factor 10 | lower end of the data, exponent approximate | experiment: definition of start and end, theory: several mechanisms. **Disagreement:** Alcator C-Mod lies far above, which allows 0.05 to 1 ms for one design |
| lower bound of the current quench (tokamak) | \(\tau_{CQ}= 5.25\cdot10^{-3}\,\kappa\,{a}^{2}\) | constraint | empirical, [Eidietis 2015](https://doi.org/10.1088/0029-5515/55/6/063030), [Eidietis 2015](https://doi.org/10.1088/0029-5515/55/6/063030) against | 20 % | bound, not a mean. Aspect ratio above 2.5, area pi k a^2, linear decay from 80 to 20 % | experiment: radiating impurities differ, theory: temperature after the quench. **Disagreement:** spherical tokamaks fall below 0.6 ms m^-2, Alcator C-Mod stays above 2.5 ms m^-2 |
| decay of an inductance over a resistance (tokamak) | \(\tau_{CQ}= \frac{0.5\,\mu_0\,\kappa\,{a}^{2}}{\,\eta_{CQ}}\) | causal | derived, common knowledge, [Insulander Bjoerk 2021](https://doi.org/10.1088/1361-6587/ac07b5) against | factor 2 | inductance factor 1, coupling to the wall neglected | inputs: temperature after the quench from radiation, resistivity with exponent -3/2 in it |
| upper bound of peaking times halo fraction (tokamak) | \(TPF= \frac{0.75}{\,F_h}\) | constraint | empirical, [Eidietis 2015](https://doi.org/10.1088/0029-5515/55/6/063030) | 20 % | \(F_h\) \(0.05\) to \(0.58\), bound, not a mean | experiment: single local sensors mix fraction and peaking, small events were not submitted. **Disagreement:** two points above the bound were removed for a stated reason |
| vertical force with current squared (tokamak) | \(F_v= 5.00\cdot10^{5}\,{I_p}^{2}\) | causal | assumed, [Sweeney 2020](https://doi.org/10.1017/S0022377820001129), [Artola 2021b](https://doi.org/10.48550/arXiv.2112.05600) | factor 2 | unmitigated, equal shape and safety factor | inputs: halo width and temperature |
| horizontal force with current and field (tokamak) | \(F_x= 2.50\cdot10^{5}\,I_p\,B\,a\) | causal | assumed, [Artola 2021b](https://doi.org/10.48550/arXiv.2112.05600) against | factor 10 | extrapolation of the largest JET events, helical kink at edge safety factor 1 | theory: path of the current between plasma and wall. **Disagreement:** simulations with realistic resistivity after mitigation give below 1 MN instead of 40 MN |
| mode amplitude at the start of the thermal quench (tokamak) | \(B_{ML}= 5.00\cdot10^{-3}\,B_\theta\) | causal | empirical, [de Vries 2016](https://doi.org/10.1088/0029-5515/56/2/026007) | 20 % | edge safety factor 3.2, internal inductance 0.9, distance of the coils as in ITER | experiment: amplitude at the wall, not in the plasma |
| relativistic friction field (tokamak) | \(E_c= \frac{0.0796\,n\,{e}^{3}\,\ln\Lambda\,\mu_0}{\,\varepsilon_0\,m_e}\) | causal | derived, [Hesslow 2019](https://doi.org/10.1088/1741-4326/ab26c2), [source](https://doi.org/10.1103/physrevlett.120.265001) against, [Granetz 2014](https://doi.org/10.1063/1.4886802) against | factor 10 | collisions only, fully ionised plasma | theory: synchrotron radiation, waves and partially ionised atoms raise it. **Disagreement:** thresholds measured in many tokamaks 5 to 10 times higher |
| largest avalanche gain from the poloidal flux (tokamak) | \(\ln G= 2.5\,I_p\) | causal | derived, [Hesslow 2019](https://doi.org/10.1088/1741-4326/ab26c2), [Sweeney 2020](https://doi.org/10.1017/S0022377820001129) | factor 2 | all flux used, no losses, pure plasma, circular cross-section. Elongation divides by its mean with the inverse | theory: loss of the seed in stochastic fields, bound electrons raise the gain |
| largest avalanche gain in a quasi-axisymmetric stellarator (stellarator) | \(\ln G= 1.4\,I_p\) | causal | simulated, [Ekmark 2026](https://doi.org/10.48550/arXiv.2607.29523) | factor 2 | precise quasi-axisymmetry with aspect ratio 6, parabolic current density, wall at 1.1 minor radii | theory: loss of the seed in stochastic fields, no measured quench |
| electrons too fast to cool with the bulk | \(n_{seed}/n_e\propto \frac{1}{\,{\tau_{TQ}}^{3.4}}\) | causal | derived, [Insulander Bjoerk 2020](https://doi.org/10.1017/S0022377820000793), [Insulander Bjoerk 2021](https://doi.org/10.1088/1361-6587/ac07b5) against | factor 10 | local exponent at 0.2 ms, 5 keV, 3e19 m^-3 and 1 MA m^-2. It is -1.3 at 0.05 ms and -7 at 0.6 ms. All electrons stay confined | inputs: duration of the thermal quench is not measured, theory: loss of the seed in the stochastic field |
| diffusion along stochastic field lines | \(\tau_{st}= \frac{1.84\cdot10^{-10}\,{a}^{2}}{\,q\,R\,{\delta B/B}^{2}}\) | causal | derived, [Svenningsson 2021](https://doi.org/10.1103/PhysRevLett.127.035001) | factor 10 | field stochastic everywhere, speed of light, orbit width below the size of the perturbation, cylinder. Remaining surfaces and islands stop the loss | inputs: amplitude and spectrum of the perturbation are not measured in the plasma |
| drift of passing relativistic electrons | `p/(e B) (R/r) m b_mn/(m iota - n)` | causal | derived, [Tinguely 2018](https://doi.org/10.1088/1741-4326/aac444) | 20 % | passing electrons far above 0.5 MeV, axisymmetry or quasi-axisymmetry. Quasi-helical symmetry replaces q by 1/(N - iota). Resonances m iota = n make islands | inputs: energy of the runaway electrons |
| energy gained during one e-folding of the avalanche | `m c^2 lnL sqrt(5 + Z)` | causal | derived, [Embreus 2018](https://doi.org/10.1017/S002237781700099X), [England 1991](https://doi.org/10.1063/1.859687) | 20 % | field far above the critical one, no losses and no synchrotron radiation, enough flux for several e-foldings. Local power law at charge 1 | theory: radiation and waves lower it near the critical field |
| avalanche during the decay of the coil currents of a stellarator (stellarator) | `e chi_0/(m c R lnL sqrt(5 + Z))` | causal | derived, [Aleynikov 2025](https://doi.org/10.48550/arXiv.2509.15721), [Geiger 2026](https://doi.org/10.1088/1361-6587/aec325), [England 1991](https://doi.org/10.1063/1.859687) | factor 2 | ionised plasma, field far above the critical one, no net current. Local power law at charge 1. No avalanche for n_20 times quench time in s above 1 in W7-X | theory: neutral gas between discharges has other friction and ionisation, seed unknown |
