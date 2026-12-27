---
title: Collisional transport, orbits and rotation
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
    coulomb_logarithm["Coulomb logarithm"]:::firm
    electron_collision_time["electron collision time"]:::firm
    ion_collision_time["ion collision time"]:::fair
    equipartition_time["time of the heat exchange between electrons and ions"]:::fair
    ion_thermal_speed["ion thermal speed sqrt(2 T/m)"]:::firm
    electron_thermal_speed["electron thermal speed sqrt(2 T/m)"]:::firm
    ion_gyroradius["thermal ion gyroradius"]:::firm
    electron_gyroradius["thermal electron gyroradius"]:::firm
    fast_ion_gyroradius["gyroradius of fast ions at birth"]:::firm
    critical_energy["energy at which electrons and ions slow a fast ion equally"]:::firm
    slowing_down_time["slowing-down time on electrons"]:::firm
    transit_frequency["transit frequency of thermal ions"]:::firm
    bounce_frequency["bounce frequency of deeply trapped thermal ions"]:::fair
    magnetic_drift_speed["magnetic drift of a thermal ion T/(e B R)"]:::firm
    precession_frequency["toroidal precession of deeply trapped thermal ions by the magnetic drift"]:::sand
    collisionality["collision frequency over bounce frequency"]:::firm
    electron_collisionality["electron collision frequency over bounce frequency"]:::firm
    mono_collisionality["ion collision frequency over transit frequency, usual in stellarators"]:::firm
    trapped_fraction["effective fraction of trapped particles"]:::fair
    banana_width["radial width of the orbit of a barely trapped thermal ion"]:::firm
    potato_width["width of thermal ion orbits near the magnetic axis"]:::fair
    helical_excursion["radial excursion of a ripple-trapped ion before its poloidal rotation reverses the drift"]:::sand
    spitzer_resistivity["resistivity without trapped particles"]:::firm
    resistivity["parallel resistivity"]:::firm
    nc_ion_heat_diffusivity["neoclassical ion heat diffusivity"]:::fair
    nc_electron_heat_diffusivity["neoclassical electron heat diffusivity"]:::sand
    nc_particle_diffusivity["neoclassical particle diffusivity"]:::sand
    nc_confinement_limit["energy confinement time with neoclassical ion losses alone"]:::sand
    electron_root_ratio["ratio of electron to ion temperature above which the electron root appears"]:::sand
    bootstrap_coefficient["coefficient of the pressure gradient in the bootstrap current"]:::firm
    bootstrap_current_density["bootstrap current density"]:::fair
    bootstrap_fraction["bootstrap over plasma current"]:::sand
    bootstrap_current["bootstrap current"]:::firm
    orbit_locality["orbit width over gradient length"]:::firm
    er_diamagnetic["electric field that balances the ion pressure gradient, counted positive inward"]:::firm
    er_toroidal_flow["electric field of the toroidal rotation, positive for rotation along the current"]:::firm
    er_poloidal_flow["electric field of the poloidal rotation in the ion diamagnetic sense"]:::firm
    electric_field["radial electric field"]:::firm
    poloidal_rotation_speed["poloidal speed of the main ions"]:::sand
    exb_rotation["toroidal angular frequency of the ExB drift E_r/(R B_theta)"]:::firm
    ntv_torque_density["torque density of a non-axisymmetric field"]:::sand
    ntv_torque["torque of a non-axisymmetric field"]:::firm
    rotation_offset["rotation at which the torque of the static field vanishes, positive against the current"]:::sand
    rotation_difference["rotation relative to the offset"]:::firm
    total_torque["sum of all torques"]:::firm
    angular_inertia["moment of inertia of the plasma"]:::firm
    toroidal_rotation["toroidal angular velocity"]:::firm
    momentum_confinement_time["confinement time of the toroidal angular momentum"]:::sand
    intrinsic_torque["torque of turbulence without external source"]:::sand
    impurity_drive["density gradient minus temperature screening"]:::sand
    impurity_gradient["normalised impurity density gradient R/L_nz"]:::sand
    fast_orbit_width["orbit width of fast ions near the axis"]:::fair
    thermalisation_time["time from birth to thermal energy"]:::firm
    ripple_well_parameter["slope of the main field over slope of the ripple"]:::firm
    stochastic_ripple_threshold["ripple above which banana orbits become stochastic"]:::sand
    fast_ion_loss_fraction["lost fraction of the fast-ion energy"]:::sand
    nonlocal_correction["relative deviation of the flux from its local value"]:::sand
    stochastic_heat_diffusivity["electron heat diffusivity of a stochastic field"]:::sand
    density["electron density"]:::input
    density -->|"-0.0298"| coulomb_logarithm
    electron_temperature["electron temperature"]:::input
    electron_temperature -->|"0.0596"| coulomb_logarithm
    electron_temperature -->|"1.5"| electron_collision_time
    density -->|"-1"| electron_collision_time
    effective_charge["effective ion charge"]:::input
    effective_charge -->|"-1"| electron_collision_time
    coulomb_logarithm -->|"-1"| electron_collision_time
    ion_mass["mean ion mass"]:::input
    ion_mass -->|"0.5"| ion_collision_time
    ion_temperature["ion temperature"]:::input
    ion_temperature -->|"1.5"| ion_collision_time
    density -->|"-1"| ion_collision_time
    coulomb_logarithm -->|"-1"| ion_collision_time
    electron_collision_time -->|"1"| equipartition_time
    ion_mass -->|"1"| equipartition_time
    ion_temperature -->|"0.5"| ion_thermal_speed
    ion_mass -->|"-0.5"| ion_thermal_speed
    electron_temperature -->|"0.5"| electron_thermal_speed
    ion_mass -->|"1"| ion_gyroradius
    ion_thermal_speed -->|"1"| ion_gyroradius
    magnetic_field["magnetic field on axis"]:::input
    magnetic_field -->|"-1"| ion_gyroradius
    electron_thermal_speed -->|"1"| electron_gyroradius
    magnetic_field -->|"-1"| electron_gyroradius
    fast_ion_mass["fast ion mass number"]:::input
    fast_ion_mass -->|"0.5"| fast_ion_gyroradius
    fast_ion_energy["birth energy of fast ions"]:::input
    fast_ion_energy -->|"0.5"| fast_ion_gyroradius
    fast_ion_charge["fast ion charge number"]:::input
    fast_ion_charge -->|"-1"| fast_ion_gyroradius
    magnetic_field -->|"-1"| fast_ion_gyroradius
    electron_temperature -->|"1"| critical_energy
    fast_ion_mass -->|"1"| critical_energy
    ion_mass -->|"-0.6667"| critical_energy
    electron_collision_time -->|"1"| slowing_down_time
    effective_charge -->|"1"| slowing_down_time
    fast_ion_mass -->|"1"| slowing_down_time
    fast_ion_charge -->|"-2"| slowing_down_time
    ion_thermal_speed -->|"1"| transit_frequency
    safety_factor["safety factor"]:::input
    safety_factor -->|"-1"| transit_frequency
    major_radius["major radius"]:::input
    major_radius -->|"-1"| transit_frequency
    local_epsilon["radius of the flux surface over major radius"]:::input
    local_epsilon -->|"0.5"| bounce_frequency
    ion_thermal_speed -->|"1"| bounce_frequency
    safety_factor -->|"-1"| bounce_frequency
    major_radius -->|"-1"| bounce_frequency
    ion_temperature -->|"1"| magnetic_drift_speed
    magnetic_field -->|"-1"| magnetic_drift_speed
    major_radius -->|"-1"| magnetic_drift_speed
    safety_factor -->|"1"| precession_frequency
    ion_temperature -->|"1"| precession_frequency
    magnetic_field -->|"-1"| precession_frequency
    local_epsilon -->|"-1"| precession_frequency
    major_radius -->|"-2"| precession_frequency
    safety_factor -->|"1"| collisionality
    major_radius -->|"1"| collisionality
    density -->|"1"| collisionality
    coulomb_logarithm -->|"1"| collisionality
    ion_temperature -->|"-2"| collisionality
    local_epsilon -->|"-1.5"| collisionality
    safety_factor -->|"1"| electron_collisionality
    major_radius -->|"1"| electron_collisionality
    density -->|"1"| electron_collisionality
    effective_charge -->|"1"| electron_collisionality
    coulomb_logarithm -->|"1"| electron_collisionality
    electron_temperature -->|"-2"| electron_collisionality
    local_epsilon -->|"-1.5"| electron_collisionality
    safety_factor -->|"1"| mono_collisionality
    major_radius -->|"1"| mono_collisionality
    ion_collision_time -->|"-1"| mono_collisionality
    ion_thermal_speed -->|"-1"| mono_collisionality
    local_epsilon -->|"0.5"| trapped_fraction
    safety_factor -->|"1"| banana_width
    ion_gyroradius -->|"1"| banana_width
    local_epsilon -->|"-0.5"| banana_width
    safety_factor -->|"0.6667"| potato_width
    ion_gyroradius -->|"0.6667"| potato_width
    major_radius -->|"0.3333"| potato_width
    local_epsilon -->|"1"| helical_excursion
    ion_temperature -->|"1"| helical_excursion
    electric_field -->|"-1"| helical_excursion
    effective_charge -->|"0.77"| spitzer_resistivity
    coulomb_logarithm -->|"1"| spitzer_resistivity
    electron_temperature -->|"-1.5"| spitzer_resistivity
    spitzer_resistivity -->|"1"| resistivity
    trapped_fraction -->|"0.86"| resistivity
    electron_collisionality -->|"-0.034"| resistivity
    safety_factor -->|"2"| nc_ion_heat_diffusivity
    ion_gyroradius -->|"2"| nc_ion_heat_diffusivity
    ion_collision_time -->|"-1"| nc_ion_heat_diffusivity
    local_epsilon -->|"-1.5"| nc_ion_heat_diffusivity
    safety_factor -->|"2"| nc_electron_heat_diffusivity
    electron_gyroradius -->|"2"| nc_electron_heat_diffusivity
    electron_collision_time -->|"-1"| nc_electron_heat_diffusivity
    local_epsilon -->|"-1.5"| nc_electron_heat_diffusivity
    safety_factor -->|"2"| nc_particle_diffusivity
    electron_gyroradius -->|"2"| nc_particle_diffusivity
    electron_collision_time -->|"-1"| nc_particle_diffusivity
    local_epsilon -->|"-1.5"| nc_particle_diffusivity
    minor_radius["minor radius"]:::input
    minor_radius -->|"2"| nc_confinement_limit
    nc_ion_heat_diffusivity -->|"-1"| nc_confinement_limit
    effective_ripple["effective helical ripple of 1/nu transport"]:::input
    effective_ripple -->|"1.5"| nc_electron_heat_diffusivity
    electron_temperature -->|"2"| nc_electron_heat_diffusivity
    electron_collision_time -->|"1"| nc_electron_heat_diffusivity
    magnetic_field -->|"-2"| nc_electron_heat_diffusivity
    major_radius -->|"-2"| nc_electron_heat_diffusivity
    effective_ripple -->|"1.5"| nc_particle_diffusivity
    electron_temperature -->|"2"| nc_particle_diffusivity
    electron_collision_time -->|"1"| nc_particle_diffusivity
    magnetic_field -->|"-2"| nc_particle_diffusivity
    major_radius -->|"-2"| nc_particle_diffusivity
    toroidal_modulation["main toroidal field harmonic over inverse aspect ratio"]:::input
    toroidal_modulation -->|"2"| nc_ion_heat_diffusivity
    ion_temperature -->|"2"| nc_ion_heat_diffusivity
    ion_collision_time -->|"-0.5"| nc_ion_heat_diffusivity
    electric_field -->|"-1.5"| nc_ion_heat_diffusivity
    local_epsilon -->|"1.5"| nc_ion_heat_diffusivity
    magnetic_field -->|"-0.5"| nc_ion_heat_diffusivity
    major_radius -->|"-0.5"| nc_ion_heat_diffusivity
    ion_mass -->|"0.1429"| electron_root_ratio
    mono_collisionality -->|"0.4286"| electron_root_ratio
    normalized_gyroradius["gyroradius over minor radius"]:::input
    normalized_gyroradius -->|"-0.4286"| electron_root_ratio
    effective_ripple -->|"-0.4286"| electron_root_ratio
    toroidal_modulation -->|"0.5714"| electron_root_ratio
    trapped_fraction -->|"0.81"| bootstrap_coefficient
    electron_collisionality -->|"-0.06"| bootstrap_coefficient
    bootstrap_coefficient -->|"1"| bootstrap_current_density
    pressure["plasma pressure"]:::input
    pressure -->|"1"| bootstrap_current_density
    poloidal_field["poloidal magnetic field"]:::input
    poloidal_field -->|"-1"| bootstrap_current_density
    pressure_length["gradient length of the pressure"]:::input
    pressure_length -->|"-1"| bootstrap_current_density
    aspect_ratio["aspect ratio"]:::input
    aspect_ratio -->|"-0.5"| bootstrap_fraction
    beta_poloidal["average pressure over poloidal magnetic pressure"]:::input
    beta_poloidal -->|"1"| bootstrap_fraction
    bootstrap_fraction -->|"1"| bootstrap_current
    plasma_current["plasma current"]:::input
    plasma_current -->|"1"| bootstrap_current
    bootstrap_coefficient -->|"1"| bootstrap_current_density
    pressure -->|"1"| bootstrap_current_density
    magnetic_field -->|"-1"| bootstrap_current_density
    local_epsilon -->|"-1"| bootstrap_current_density
    symmetry_transform["transform relative to the direction of quasisymmetry"]:::input
    symmetry_transform -->|"-1"| bootstrap_current_density
    pressure_length -->|"-1"| bootstrap_current_density
    ion_gyroradius -->|"1"| orbit_locality
    local_epsilon -->|"-0.5"| orbit_locality
    symmetry_transform -->|"-1"| orbit_locality
    ion_temperature_length["gradient length of the ion temperature"]:::input
    ion_temperature_length -->|"-1"| orbit_locality
    pressure -->|"1"| bootstrap_current
    minor_radius -->|"1"| bootstrap_current
    magnetic_field -->|"-1"| bootstrap_current
    rotational_transform["rotational transform over 2 pi"]:::input
    rotational_transform -->|"-1"| bootstrap_current
    ion_temperature -->|"1"| er_diamagnetic
    pressure_length -->|"-1"| er_diamagnetic
    toroidal_rotation -->|"1"| er_toroidal_flow
    major_radius -->|"1"| er_toroidal_flow
    poloidal_field -->|"1"| er_toroidal_flow
    poloidal_rotation_speed -->|"1"| er_poloidal_flow
    magnetic_field -->|"1"| er_poloidal_flow
    er_toroidal_flow -->|"+"| electric_field
    er_poloidal_flow -->|"+"| electric_field
    er_diamagnetic -->|"+"| electric_field
    ion_temperature -->|"1"| poloidal_rotation_speed
    magnetic_field -->|"-1"| poloidal_rotation_speed
    ion_temperature_length -->|"-1"| poloidal_rotation_speed
    electric_field -->|"1"| exb_rotation
    major_radius -->|"-1"| exb_rotation
    poloidal_field -->|"-1"| exb_rotation
    ion_temperature -->|"1"| electric_field
    pressure_length -->|"-1"| electric_field
    pressure -->|"1"| ntv_torque_density
    ion_collision_time -->|"1"| ntv_torque_density
    local_epsilon -->|"1.5"| ntv_torque_density
    toroidal_mode["toroidal mode number"]:::input
    toroidal_mode -->|"2"| ntv_torque_density
    field_perturbation["resonant or non-axisymmetric field over B in the plasma"]:::input
    field_perturbation -->|"2"| ntv_torque_density
    rotation_difference -->|"1"| ntv_torque_density
    ntv_torque_density -->|"1"| ntv_torque
    volume["plasma volume"]:::input
    volume -->|"1"| ntv_torque
    ion_temperature -->|"1"| rotation_offset
    poloidal_field -->|"-1"| rotation_offset
    major_radius -->|"-1"| rotation_offset
    ion_temperature_length -->|"-1"| rotation_offset
    toroidal_rotation -->|"+"| rotation_difference
    rotation_offset -->|"+"| rotation_difference
    beam_torque["torque of neutral beams"]:::input
    beam_torque -->|"+"| total_torque
    intrinsic_torque -->|"+"| total_torque
    ntv_torque -->|"+"| total_torque
    density -->|"1"| angular_inertia
    ion_mass -->|"1"| angular_inertia
    volume -->|"1"| angular_inertia
    major_radius -->|"2"| angular_inertia
    total_torque -->|"1"| toroidal_rotation
    momentum_confinement_time -->|"1"| toroidal_rotation
    angular_inertia -->|"-1"| toroidal_rotation
    confinement_time["energy confinement time"]:::input
    confinement_time -->|"1"| momentum_confinement_time
    ion_temperature -->|"1"| intrinsic_torque
    normalized_gyroradius -->|"-1.5"| intrinsic_torque
    collisionality -->|"0.26"| intrinsic_torque
    density_gradient["normalised density gradient R/L_n"]:::input
    density_gradient -->|"+"| impurity_drive
    temperature_gradient["normalised temperature gradient R/L_T"]:::input
    temperature_gradient -->|"+"| impurity_drive
    impurity_charge["charge number of the impurity"]:::input
    impurity_charge -->|"1"| impurity_gradient
    impurity_drive -->|"1"| impurity_gradient
    impurity_charge -->|"1"| impurity_gradient
    electric_field -->|"1"| impurity_gradient
    major_radius -->|"1"| impurity_gradient
    ion_temperature -->|"-1"| impurity_gradient
    safety_factor -->|"0.6667"| fast_orbit_width
    fast_ion_gyroradius -->|"0.6667"| fast_orbit_width
    major_radius -->|"0.3333"| fast_orbit_width
    slowing_down_time -->|"1"| thermalisation_time
    fast_ion_energy -->|"0.48"| thermalisation_time
    critical_energy -->|"-0.48"| thermalisation_time
    local_epsilon -->|"1"| ripple_well_parameter
    coil_number["number of toroidal field coils"]:::input
    coil_number -->|"-1"| ripple_well_parameter
    safety_factor -->|"-1"| ripple_well_parameter
    toroidal_ripple["toroidal field ripple at the edge"]:::input
    toroidal_ripple -->|"-1"| ripple_well_parameter
    local_epsilon -->|"1.5"| stochastic_ripple_threshold
    coil_number -->|"-1.5"| stochastic_ripple_threshold
    safety_factor -->|"-1.5"| stochastic_ripple_threshold
    fast_ion_gyroradius -->|"-1"| stochastic_ripple_threshold
    safety_factor_slope["radial derivative of the safety factor"]:::input
    safety_factor_slope -->|"-1"| stochastic_ripple_threshold
    toroidal_ripple -->|"1"| fast_ion_loss_fraction
    stochastic_ripple_threshold -->|"-1"| fast_ion_loss_fraction
    gamma_c["misalignment of the contours of the second invariant with flux surfaces"]:::input
    gamma_c -->|"1"| fast_ion_loss_fraction
    banana_width -->|"1"| orbit_locality
    ion_temperature_length -->|"-1"| orbit_locality
    orbit_locality -->|"1"| nonlocal_correction
    safety_factor -->|"1"| stochastic_heat_diffusivity
    major_radius -->|"1"| stochastic_heat_diffusivity
    electron_thermal_speed -->|"1"| stochastic_heat_diffusivity
    field_perturbation -->|"2"| stochastic_heat_diffusivity
```

## Quantities

| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |
|---|---|---|---|---|---|---|
| radius of the flux surface over major radius | \(\epsilon\) | 1 | \(0.03\) to \(0.35\) | \(0.02\) to \(0.15\) | 5 % | equilibrium reconstruction |
| effective fraction of trapped particles | \(f_t\) | 1 | \(0.2\) to \(0.75\) | \(0.2\) to \(0.7\) | - |  |
| transit frequency of thermal ions | \(\omega_t\) | rad s^-1 | \(1.00\cdot10^{4}\) to \(2.00\cdot10^{6}\) | \(1.00\cdot10^{4}\) to \(2.00\cdot10^{6}\) | - |  |
| bounce frequency of deeply trapped thermal ions | \(\omega_b\) | rad s^-1 | \(3000\) to \(1.00\cdot10^{6}\) | \(3000\) to \(1.00\cdot10^{6}\) | - |  |
| magnetic drift of a thermal ion T/(e B R) | \(v_d\) | m s^-1 | \(20\) to \(3000\) | \(20\) to \(1000\) | - |  |
| toroidal precession of deeply trapped thermal ions by the magnetic drift | \(\omega_d\) | rad s^-1 | \(300\) to \(1.00\cdot10^{5}\) | - | - |  |
| radial width of the orbit of a barely trapped thermal ion | \(w_b\) | m | \(3.00\cdot10^{-3}\) to \(0.15\) | - | - |  |
| width of thermal ion orbits near the magnetic axis | \(w_p\) | m | \(0.02\) to \(0.4\) | - | - |  |
| electron collision frequency over bounce frequency | \(\nu_{*e}\) | 1 | \(5.00\cdot10^{-3}\) to \(10\) | \(5.00\cdot10^{-3}\) to \(10\) | 20 % | from density and temperature |
| ion collision frequency over transit frequency, usual in stellarators | \(\nu^\star\) | 1 | \(1.00\cdot10^{-4}\) to \(1\) | \(1.00\cdot10^{-4}\) to \(1\) | 20 % | from density and temperature |
| time of the heat exchange between electrons and ions | \(\tau_{ei}\) | s | \(1.00\cdot10^{-3}\) to \(1\) | \(1.00\cdot10^{-3}\) to \(1\) | - |  |
| radial excursion of a ripple-trapped ion before its poloidal rotation reverses the drift | \(\Delta_h\) | m | - | \(1.00\cdot10^{-3}\) to \(0.3\) | - |  |
| orbit width over gradient length | \(w/L\) | 1 | \(5.00\cdot10^{-3}\) to \(1\) | \(5.00\cdot10^{-3}\) to \(1\) | - |  |
| relative deviation of the flux from its local value | \(\delta_{nl}\) | 1 | - | - | - |  |
| resistivity without trapped particles | \(\eta_S\) | ohm m | \(1.00\cdot10^{-10}\) to \(1.00\cdot10^{-6}\) | \(1.00\cdot10^{-10}\) to \(1.00\cdot10^{-6}\) | - |  |
| neoclassical ion heat diffusivity | \(\chi_i^{nc}\) | m^2 s^-1 | \(5.00\cdot10^{-3}\) to \(3\) | \(5.00\cdot10^{-3}\) to \(5\) | factor 2 | ion power balance where turbulence is suppressed |
| neoclassical electron heat diffusivity | \(\chi_e^{nc}\) | m^2 s^-1 | \(1.00\cdot10^{-4}\) to \(0.1\) | \(5.00\cdot10^{-3}\) to \(10\) | - |  |
| neoclassical particle diffusivity | \(D^{nc}\) | m^2 s^-1 | \(1.00\cdot10^{-5}\) to \(0.1\) | \(1.00\cdot10^{-3}\) to \(2\) | - |  |
| effective helical ripple of 1/nu transport | \(\epsilon_{eff}\) | 1 | - | \(1.00\cdot10^{-3}\) to \(0.1\) | - |  |
| main toroidal field harmonic over inverse aspect ratio | \(b_{10}/\epsilon_t\) | 1 | \(1\) to \(1\) | \(0.2\) to \(1\) | - |  |
| measured over neoclassical ion heat diffusivity | \(\chi/\chi^{nc}\) | 1 | \(1\) to \(30\) | \(1\) to \(30\) | factor 2 | power balance |
| energy confinement time with neoclassical ion losses alone | \(\tau_E^{nc}\) | s | \(0.05\) to \(100\) | \(0.05\) to \(50\) | - |  |
| electron heat diffusivity of a stochastic field | \(\chi_{st}\) | m^2 s^-1 | \(0.01\) to \(1.00\cdot10^{4}\) | \(0.01\) to \(1.00\cdot10^{4}\) | - |  |
| ratio of electron to ion temperature above which the electron root appears | \((T_e/T_i)_{crit}\) | 1 | - | \(1\) to \(5\) | - |  |
| density gradient minus temperature screening | \(R/L_n-H R/L_T\) | 1 | - | - | - |  |
| normalised impurity density gradient R/L_nz | \(R/L_{nz}\) | 1 | \(-50\) to \(50\) | \(-50\) to \(50\) | factor 2 | spectroscopy, soft X-rays |
| coefficient of the pressure gradient in the bootstrap current | \(L_{31}\) | 1 | \(0.05\) to \(0.8\) | \(0.05\) to \(0.8\) | - |  |
| bootstrap current density | \(j_{bs}\) | A m^-2 | \(1.00\cdot10^{4}\) to \(3.00\cdot10^{6}\) | \(100\) to \(5.00\cdot10^{5}\) | factor 2 | current profile minus driven parts |
| bootstrap over plasma current | \(f_{bs}\) | 1 | \(0.05\) to \(0.9\) | - | 20 % | loop voltage, current balance |
| transform relative to the direction of quasisymmetry | \(|\iota-N|\) | 1 | - | \(0.3\) to \(4\) | - |  |
| gradient length of the pressure | \(L_p\) | m | \(0.01\) to \(2\) | \(0.01\) to \(1\) | 20 % | derivative of a fitted profile |
| gradient length of the ion temperature | \(L_{Ti}\) | m | \(0.02\) to \(3\) | \(0.02\) to \(1\) | 20 % | derivative of a fitted profile |
| electric field that balances the ion pressure gradient, counted positive inward | \(E_p\) | V m^-1 | \(1000\) to \(1.00\cdot10^{5}\) | \(1000\) to \(5.00\cdot10^{4}\) | 20 % | fitted profiles |
| electric field of the toroidal rotation, positive for rotation along the current | \(v_\phi B_\theta\) | V m^-1 | \(100\) to \(2.00\cdot10^{5}\) | - | 5 % | charge exchange spectroscopy |
| electric field of the poloidal rotation in the ion diamagnetic sense | \(v_\theta B_\phi\) | V m^-1 | \(100\) to \(1.00\cdot10^{5}\) | - | factor 2 | charge exchange spectroscopy |
| poloidal speed of the main ions | \(v_\theta\) | m s^-1 | \(100\) to \(3.00\cdot10^{4}\) | - | factor 2 | charge exchange spectroscopy with corrections by atomic physics |
| toroidal angular frequency of the ExB drift E_r/(R B_theta) | \(\omega_E\) | rad s^-1 | \(1000\) to \(3.00\cdot10^{5}\) | - | 20 % | force balance of impurities |
| rotation at which the torque of the static field vanishes, positive against the current | \(\Omega_*\) | rad s^-1 | \(1000\) to \(1.00\cdot10^{5}\) | - | factor 2 | rotation at which fields neither brake nor drive |
| rotation relative to the offset | \(\Omega-\Omega_*\) | rad s^-1 | \(1000\) to \(3.00\cdot10^{5}\) | - | - |  |
| field in the plasma over vacuum field | \(A_p\) | 1 | \(0.1\) to \(10\) | \(0.1\) to \(10\) | - |  |
| non-axisymmetric displacement of a flux surface | \(\xi\) | m | \(1.00\cdot10^{-4}\) to \(0.03\) | - | factor 2 | shift of soft X-ray or temperature profiles |
| torque density of a non-axisymmetric field | \(t_{NTV}\) | N m^-2 | \(1.00\cdot10^{-3}\) to \(5\) | - | factor 2 | change of rotation, needs momentum transport |
| torque of a non-axisymmetric field | \(T_{NTV}\) | N m | \(0.05\) to \(100\) | - | factor 2 | change of rotation after the field is switched on |
| torque of turbulence without external source | \(T_{int}\) | N m | \(0.1\) to \(40\) | - | factor 2 | beam torque needed for zero rotation |
| sum of all torques | \(T\) | N m | \(0.1\) to \(50\) | - | - |  |
| moment of inertia of the plasma | \(I\) | kg m^2 | \(1.00\cdot10^{-7}\) to \(0.2\) | \(1.00\cdot10^{-7}\) to \(0.1\) | 5 % | density profile |
| confinement time of the toroidal angular momentum | \(\tau_\phi\) | s | \(0.01\) to \(5\) | - | 20 % | rotation over torque, modulation |
| diffusivity of the toroidal momentum | \(\chi_\phi\) | m^2 s^-1 | \(0.2\) to \(5\) | - | factor 2 | modulated beams |
| orbit width of fast ions near the axis | \(w_f\) | m | \(0.03\) to \(0.6\) | - | - |  |
| time from birth to thermal energy | \(\tau_{th}\) | s | \(3.00\cdot10^{-3}\) to \(3\) | \(3.00\cdot10^{-3}\) to \(3\) | 20 % | decay of neutrons |
| lost fraction of the fast-ion energy | \(f_L\) | 1 | \(1.00\cdot10^{-3}\) to \(0.3\) | \(1.00\cdot10^{-3}\) to \(0.5\) | factor 2 | scintillator probes, infrared cameras |
| misalignment of the contours of the second invariant with flux surfaces | \(\Gamma_c\) | 1 | - | \(1.00\cdot10^{-4}\) to \(0.1\) | - |  |
| toroidal field ripple at the edge | \(\delta\) | 1 | \(1.00\cdot10^{-4}\) to \(0.02\) | - | 1 % | coil geometry |
| radial derivative of the safety factor | \(q^{\prime}\) | m^-1 | \(0.3\) to \(10\) | - | 20 % | reconstruction |
| slope of the main field over slope of the ripple | \(\alpha_r\) | 1 | \(0.1\) to \(100\) | - | - |  |
| ripple above which banana orbits become stochastic | \(\delta_s\) | 1 | \(1.00\cdot10^{-5}\) to \(0.01\) | - | - |  |
| electron thermal speed sqrt(2 T/m) | \(v_{Te}\) | m s^-1 | \(1.30\cdot10^{7}\) to \(1.00\cdot10^{8}\) | \(1.30\cdot10^{7}\) to \(1.00\cdot10^{8}\) | - |  |
| thermal electron gyroradius | \(\rho_e\) | m | \(1.00\cdot10^{-5}\) to \(5.00\cdot10^{-4}\) | \(1.00\cdot10^{-5}\) to \(5.00\cdot10^{-4}\) | - |  |
| charge number of the impurity | \(Z_z\) | 1 | \(2\) to \(50\) | \(2\) to \(50\) | 5 % | spectroscopy |
| torque of neutral beams | \(T_{NBI}\) | N m | \(0.1\) to \(40\) | - | 20 % | calculated, tested by modulation |
| birth energy of fast ions | \(E_b\) | keV | \(30\) to \(3520\) | \(30\) to \(3520\) | 1 % | injector, nuclear reaction |
| fast ion mass number | \(A_b\) | 1 | \(1\) to \(4\) | \(1\) to \(4\) | 1 % | species |
| fast ion charge number | \(Z_b\) | 1 | \(1\) to \(2\) | \(1\) to \(2\) | 1 % | species |
| gyroradius of fast ions at birth | \(\rho_b\) | m | \(5.00\cdot10^{-3}\) to \(0.15\) | \(5.00\cdot10^{-3}\) to \(0.1\) | - |  |
| energy at which electrons and ions slow a fast ion equally | \(E_c\) | keV | \(10\) to \(1000\) | \(10\) to \(700\) | - |  |
| slowing-down time on electrons | \(\tau_s\) | s | \(5.00\cdot10^{-3}\) to \(3\) | \(5.00\cdot10^{-3}\) to \(3\) | 20 % | decay of neutrons or stored energy |
| number of toroidal field coils | \(N\) | 1 | \(12\) to \(32\) | - | - |  |

## Relations

| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |
|---|---|---|---|---|---|---|
| electron Coulomb logarithm | `38.2 - log(density)/2 + log(electron_temperature)` | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 5 % | \(T_e\) \(0.05\) to \(40\), weakly coupled plasma, exponents at 5 keV and 1e20 m^-3, the coefficient reproduces the formula there | theory: cut-offs of the Coulomb integral are defined to leading order in 1/ln(Lambda) |
| Braginskii time of electrons on ions | \(\tau_e= \frac{47.25\,{\varepsilon_0}^{2}\,{m_e}^{0.5}\,{T_e}^{1.5}}{\,n\,Z_{eff}\,{e}^{4}\,\ln\Lambda}\) | causal | derived, [Trintchouk 2003](https://doi.org/10.1063/1.1528612) | 5 % | Maxwellian electrons, small relative flow | nothing: checked through the resistivity |
| Braginskii time of ions with charge 1 | \(\tau_i= \frac{66.82\,{\varepsilon_0}^{2}\,{m_p}^{0.5}\,{M}^{0.5}\,{T_i}^{1.5}}{\,n\,{e}^{4}\,\ln\Lambda}\) | causal | derived, [Helander 2002](https://openlibrary.org/isbn/0521807980) | 20 % | pure plasma with charge 1 | inputs: impurities shorten the time by up to the effective charge, ion density set equal to the electron density |
| heat exchange between electrons and ions | \(\tau_{ei}= \frac{0.5\,\tau_e\,M\,m_p}{\,m_e}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | Q = 3/2 n (Te - Ti)/tau, charge 1 | experiment: exchange is a small difference of two temperatures in hot plasmas |
| definition | \(v_{Ti}= \frac{1.414\,{T_i}^{0.5}}{\,{m_p}^{0.5}\,{M}^{0.5}}\) | definition | definition | exact |  | nothing: definition |
| definition | \(v_{Te}= \frac{1.414\,{T_e}^{0.5}}{\,{m_e}^{0.5}}\) | definition | definition | exact |  | nothing: definition, relativistic above 50 keV |
| definition | \(\rho_i= \frac{\,m_p\,M\,v_{Ti}}{\,e\,B}\) | definition | definition | exact |  | nothing: definition for charge 1 |
| definition | \(\rho_e= \frac{\,m_e\,v_{Te}}{\,e\,B}\) | definition | definition | exact |  | nothing: definition |
| definition | \(\rho_b= \frac{4.57\cdot10^{-3}\,{A_b}^{0.5}\,{E_b}^{0.5}}{\,Z_b\,B}\) | definition | definition | exact |  | nothing: definition |
| equal friction on electrons and ions | \(E_c= \frac{14.8\,T_e\,A_b}{\,{M}^{0.6667}}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227), [Lazerson 2021](https://doi.org/10.1088/1741-4326/ac0771) | 5 % | hydrogen isotopes, 32 T_e for alpha particles in deuterium and tritium | nothing: same collisions as resistivity |
| friction of fast ions on electrons | \(\tau_s= \frac{\,\tau_e\,Z_{eff}\,A_b\,m_p}{\,m_e\,{Z_b}^{2}}\) | causal | derived, [Lazerson 2021](https://doi.org/10.1088/1741-4326/ac0771), [Medley 1998](https://doi.org/10.1088/0029-5515/38/9/303), [Lazerson 2021](https://doi.org/10.1088/1741-4326/ac0771) | 5 % | fast ion slower than electrons, momentum e-folding time | inputs: electron temperature to the power 1.5 |
| definition | \(\omega_t= \frac{\,v_{Ti}}{\,q\,R}\) | definition | definition | exact |  | nothing: definition |
| bounce motion at the field minimum | \(\omega_b= \frac{0.7071\,{\epsilon}^{0.5}\,v_{Ti}}{\,q\,R}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | deeply trapped, large aspect ratio | theory: large aspect ratio, the frequency falls to zero at the trapped boundary |
| drift of a thermal ion by gradient and curvature | \(v_d= \frac{1000\,T_i}{\,B\,R}\) | causal | derived, common knowledge | 5 % | one half of the drift with isotropic velocity, normalisation of the stellarator benchmark | nothing: guiding-centre theory |
| toroidal precession of deeply trapped ions (tokamak) | \(\omega_d= \frac{1000\,q\,T_i}{\,B\,\epsilon\,{R}^{2}}\) | causal | derived, [Albert 2016](https://doi.org/10.1063/1.4961084) | factor 2 | deeply trapped, no shear, circular surfaces | theory: changes sign with pitch angle and with magnetic shear |
| ion collisionality in the convention of Sauter | \(\nu_*= \frac{4.90\cdot10^{-24}\,q\,R\,n\,\ln\Lambda}{\,{T_i}^{2}\,{\epsilon}^{1.5}}\) | definition | definition | exact | charge 1, 1 marks the transition from banana to plateau. In stellarators q = 1/iota | inputs: conventions differ by the square root of 2 and by epsilon^1.5, values from papers are comparable only with the definition |
| electron collisionality in the convention of Sauter | \(\nu_{*e}= \frac{6.92\cdot10^{-24}\,q\,R\,n\,Z_{eff}\,\ln\Lambda}{\,{T_e}^{2}\,{\epsilon}^{1.5}}\) | definition | definition | exact |  | inputs: conventions differ |
| collisionality in the convention of stellarators | \(\nu^\star= \frac{\,q\,R}{\,\tau_i\,v_{Ti}}\) | definition | definition | exact |  | nothing: definition at the thermal speed |
| effective trapped fraction at large aspect ratio | \(f_t= 1.46\,{\epsilon}^{0.5}\) | causal | derived, [Helander 2002](https://openlibrary.org/isbn/0521807980) | 20 % | \(\epsilon\) \(0\) to \(0.2\), circular surfaces, next term -0.46 epsilon^1.5 | theory: overestimates above epsilon 0.2, where the integral over the actual field replaces it |
| local trapped fraction at the field minimum | \(f_t= 1.414\,{\epsilon}^{0.5}\) | causal | derived, common knowledge | 20 % | exact form sqrt(2 epsilon/(1 + epsilon)) | theory: a local value, not the flux average that enters transport |
| width from the canonical momentum (tokamak) | \(w_b= \frac{1.414\,q\,\rho_i}{\,{\epsilon}^{0.5}}\) | causal | proven, [Wesson 2004](https://openlibrary.org/isbn/0198509227), [Eder 2020](https://doi.org/10.1063/5.0022117) | 5 % | axisymmetry, barely trapped, w smaller than r | theory: orbit thinner than the distance to the axis and than the length of the poloidal field |
| width of orbits near the axis (tokamak) | \(w_p= \,{q}^{0.6667}\,{\rho_i}^{0.6667}\,{R}^{0.3333}\) | causal | derived, [Satake 2002](https://doi.org/10.1063/1.1499952) | 20 % | distance to the axis smaller than the width itself | experiment: profiles are flat and poorly resolved within this radius |
| excursion of a ripple-trapped ion limited by poloidal ExB rotation (stellarator) | \(\Delta_h= \frac{1000\,\epsilon\,T_i}{\,E_r}\) | causal | derived, common knowledge | factor 2 | ExB rotation faster than the poloidal magnetic drift | theory: diverges for E_r to 0, where the magnetic drift within the surface takes over |
| Spitzer resistivity with electron collisions | \(\eta_S= \frac{1.66\cdot10^{-9}\,{Z_{eff}}^{0.77}\,\ln\Lambda}{\,{T_e}^{1.5}}\) | causal | derived, [Kikuchi 1995](https://doi.org/10.1088/0741-3335/37/11/003) | 5 % | \(Z_{eff}\) \(1\) to \(4\), temperature in keV, exponent of the charge fitted to the formula of Sauter within 2 %, no runaway electrons | inputs: effective charge and its profile |
| trapped particles carry no current (tokamak) | `spitzer_resistivity/(1 - 1.21 X + 0.54 X^2 - 0.33 X^3), X = f_t/(1 + 0.25 (1 - 0.7 f_t) sqrt(nu) + 0.61 (1 - 0.41 f_t) nu)` | causal | derived, [Kikuchi 1995](https://doi.org/10.1088/0741-3335/37/11/003), [Redl 2021](https://doi.org/10.1063/5.0012664) | 5 % | \(f_t\) \(0\) to \(0.9\), \(\nu_{*e}\) \(1.00\cdot10^{-3}\) to \(100\), effective charge 1, exponents and coefficient at a trapped fraction of 0.5 and collisionality 0.05, factor 1.94 there, 3.0 at 0.7 | inputs: effective charge, the formula is checked only together with it |
| trapped particles in the collisionless limit, older fit (tokamak) | `spitzer_resistivity/(1 - 1.36 f_t + 0.59 f_t^2 - 0.23 f_t^3)` | causal | derived, [Redl 2021](https://doi.org/10.1063/5.0012664) | 20 % | effective charge 1, exponents at a trapped fraction of 0.5 | theory: the fit of 1999 deviates by 11 % from that of 2021 at a trapped fraction of 0.5 |
| banana regime (tokamak) | \(\chi_i^{nc}= \frac{1.2\,{q}^{2}\,{\rho_i}^{2}}{\,\tau_i\,{\epsilon}^{1.5}}\) | causal | derived, [Avdeeva 2023](https://doi.org/10.1088/1741-4326/acfc56), [Belli 2008](https://doi.org/10.1088/0741-3335/50/9/095010), [Satake 2002](https://doi.org/10.1063/1.1499952) against, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | \(\nu_*\) \(0\) to \(0.3\), \(\epsilon\) \(0.1\) to \(0.3\), coefficient 0.66 + 1.88 epsilon^0.5 - 1.54 epsilon, 1.10 to 1.23 in the range. The fit overestimates at medium aspect ratio | theory: local limit, fails where orbits are as wide as the gradient length. **Disagreement:** ion heat flux below the local value near the axis in calculations with full orbits |
| plateau regime, independent of collisions | \(\chi_i^{nc}= \frac{1.329\,q\,{\rho_i}^{2}\,v_{Ti}}{\,R}\) | causal | derived, [Helander 2002](https://openlibrary.org/isbn/0521807980) | 20 % | \(\nu_*\) \(1\) to \(10\), coefficient 3 sqrt(pi)/4 for zero particle flux. In stellarators q = 1/iota times the squared ratio of the toroidal harmonic to the inverse aspect ratio. Hot cores lie below this collisionality, where the banana value holds | theory: a plateau exists only at large aspect ratio |
| Pfirsch-Schluter regime | \(\chi_i^{nc}= \frac{1.6\,{q}^{2}\,{\rho_i}^{2}}{\,\tau_i}\) | causal | derived, [Helander 2002](https://openlibrary.org/isbn/0521807980) | 20 % | \(\nu_*\) \(20\) to \(1000\), mean free path shorter than q R, classical part 1/q^2 smaller. Optimised stellarators reduce it by the ratio of parallel to perpendicular current | inputs: only the edge of cold plasmas is in this regime, where sources and neutrals matter |
| electrons in the banana regime (tokamak) | \(\chi_e^{nc}= \frac{1.81\,{q}^{2}\,{\rho_e}^{2}}{\,\tau_e\,{\epsilon}^{1.5}}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | factor 2 | \(\nu_{*e}\) \(0\) to \(0.3\), flat density. With a density gradient that stops the particle flux 1.23 | theory: irrelevant for measured electron losses, which are turbulent |
| ambipolar particle diffusion, banana regime (tokamak) | \(D^{nc}= \frac{2.24\,{q}^{2}\,{\rho_e}^{2}}{\,\tau_e\,{\epsilon}^{1.5}}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | factor 2 | \(\nu_{*e}\) \(0\) to \(0.3\), equal temperatures of electrons and ions | experiment: hidden below turbulent diffusion |
| ambipolar particle diffusion, Pfirsch-Schluter regime (tokamak) | \(D^{nc}= \frac{1.34\,{q}^{2}\,{\rho_e}^{2}}{\,\tau_e}\) | causal | derived, [Helander 2002](https://openlibrary.org/isbn/0521807980) | 20 % | \(\nu_{*e}\) \(20\) to \(1000\), equal temperatures, effective charge 1 | experiment: edge only |
| measured transport as a multiple of the neoclassical one | \(\chi= \,\chi_i^{nc}\,\chi/\chi^{nc}\) | definition | definition | exact |  | theory: the factor is turbulence, neoclassical theory gives the lower bound 1 |
| upper bound of the confinement time | \(\tau_E^{nc}= \frac{0.26\,{a}^{2}}{\,\chi_i^{nc}}\) | causal | derived, common knowledge | factor 2 | parabolic decay mode, 3/2 a^2/5.78, all heat lost by one species | theory: constant diffusivity, one species |
| electrons in the 1/nu regime (stellarator) | \(\chi_e^{nc}= \frac{2.15\cdot10^{7}\,{\epsilon_{eff}}^{1.5}\,{T_e}^{2}\,\tau_e}{\,{B}^{2}\,{R}^{2}}\) | causal | derived, [Beidler 2011](https://doi.org/10.1088/0029-5515/51/7/076001), [Beidler 2021](https://doi.org/10.1038/s41586-021-03687-w), [Nemov 1999](https://doi.org/10.1063/1.873749), [Bozhenkov 2020](https://doi.org/10.1088/1741-4326/ab7867) | 20 % | \(\nu^\star\) \(1.00\cdot10^{-5}\) to \(0.01\), temperature exponent 3.5 with the collision time, zero particle flux, effective charge 1, small electric field | experiment: no plasma in which this flux was measured apart from turbulence |
| electrons in the 1/nu regime (stellarator) | \(D^{nc}= \frac{4.29\cdot10^{6}\,{\epsilon_{eff}}^{1.5}\,{T_e}^{2}\,\tau_e}{\,{B}^{2}\,{R}^{2}}\) | causal | derived, [Thienpondt 2023](https://doi.org/10.1103/PhysRevResearch.5.L022053) against | 20 % | coefficient of the density gradient and the electric field, 3.5 times larger for the temperature gradient | experiment: density profiles contradict the flux without turbulence. **Disagreement:** predicts hollow density profiles, W7-X measures flat or weakly peaked ones |
| ions in the 1/nu regime (stellarator) | \(\chi_i^{nc}= \frac{3.60\cdot10^{7}\,{\epsilon_{eff}}^{1.5}\,{T_i}^{2}\,\tau_i}{\,{B}^{2}\,{R}^{2}}\) | causal | derived, common knowledge | factor 2 | electric field near zero, upper bound of the ion loss. Exceeds the usual values at 10 keV, because the electric field moves the ions to the sqrt(nu) regime | theory: ions leave the regime as soon as the ambipolar field exists |
| ions in the sqrt(nu) regime (stellarator) | \(\chi_i^{nc}= \frac{1.22\cdot10^{6}\,{b_{10}/\epsilon_t}^{2}\,{T_i}^{2}\,{\epsilon}^{1.5}}{\,{\tau_i}^{0.5}\,{E_r}^{1.5}\,{B}^{0.5}\,{R}^{0.5}}\) | causal | derived, [Kuczynski 2024](https://doi.org/10.1088/1741-4326/ad2d3b), [Landreman 2014](https://doi.org/10.1063/1.4870077) | factor 2 | low collisionality with a large electric field, set by the toroidal harmonic and not by the effective ripple | inputs: electric field to the power -1.5 |
| ions in the nu regime (stellarator) | \(\chi_i^{nc}\propto \frac{\,{T_i}^{2}}{\,{E_r}^{2}\,\tau_i}\) | causal | derived, [Beidler 2011](https://doi.org/10.1088/0029-5515/51/7/076001) | factor 2 | collisions slower than detrapping by the drift | inputs: electric field squared, coefficient depends on the field |
| transition to the electron root (stellarator) | \((T_e/T_i)_{crit}\propto \frac{\,{M}^{0.1429}\,{\nu^\star}^{0.4286}\,{b_{10}/\epsilon_t}^{0.5714}}{\,{\rho_*}^{0.4286}\,{\epsilon_{eff}}^{0.4286}}\) | causal | derived, [Kuczynski 2024](https://doi.org/10.1088/1741-4326/ad2d3b) | factor 2 | electrons in the 1/nu, ions in the sqrt(nu) regime | theory: the constant was chosen to match the reference calculation |
| fit to the drift-kinetic code NEO | `1.52 X - 0.76 X^2 + 0.034 X^3 + 0.21 X^4, X = f_t/(1 + 0.67 (1 - 0.7 f_t) sqrt(nu) + (0.52 + 0.086 sqrt(nu)) (1 + 0.87 f_t) nu)` | causal | derived, [Redl 2021](https://doi.org/10.1063/5.0012664), [Koh 2012](https://doi.org/10.1063/1.4736953) | 5 % | \(\nu_{*e}\) \(1.00\cdot10^{-3}\) to \(100\), effective charge 1, exponents and coefficient at a trapped fraction of 0.5 and collisionality 0.05 | theory: local, axisymmetric or quasisymmetric. **Disagreement:** the formula of Sauter is inaccurate at the high collisionality of the edge and with impurities |
| current driven by the pressure gradient (tokamak) | \(j_{bs}= \frac{0.7\,L_{31}\,p}{\,B_\theta\,L_p}\) | causal | derived, [Kikuchi 1995](https://doi.org/10.1088/0741-3335/37/11/003) | 20 % | equal temperatures. Factor 1 for a density gradient, 0.57 for a temperature gradient alone, 0.79 for equal gradient lengths | inputs: gradients of fitted profiles, split into density and temperature |
| global scaling (tokamak) | \(f_{bs}= \frac{0.5\,\beta_p}{\,{A}^{0.5}}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | factor 2 | constant 0.3 to 0.7 depending on the profiles | inputs: profiles hidden in the constant |
| definition of the fraction (tokamak) | \(I_{bs}= \,f_{bs}\,I_p\) | definition | definition | exact |  | nothing: definition |
| tokamak formula in a quasisymmetric stellarator (stellarator) | \(j_{bs}= \frac{0.7\,L_{31}\,p}{\,B\,\epsilon\,|\iota-N|\,L_p}\) | causal | derived, [Landreman 2022](https://doi.org/10.1063/5.0098166), [Schmitt 2014](https://doi.org/10.1063/1.4895899) | 20 % | precise quasisymmetry. The current changes sign in quasihelical fields | theory: deviations from the symmetry, and an ambipolar field that is hard to determine. **Disagreement:** HSX follows only the trend |
| banana width in a quasisymmetric field over the gradient length (stellarator) | \(w/L= \frac{1.414\,\rho_i}{\,{\epsilon}^{0.5}\,|\iota-N|\,L_{Ti}}\) | causal | proven, common knowledge | 5 % | large transform relative to the symmetry makes orbits thin in quasihelical fields | theory: exact quasisymmetry |
| scaling without symmetry (stellarator) | \(I_{bs}\propto \frac{\,p\,a}{\,B\,\iota}\) | causal | derived, [Neuner 2021](https://doi.org/10.1088/1741-4326/abd61a), [Albert 2025](https://doi.org/10.1017/S0022377825000200) | 20 % | \(I_{bs}\) \(-7.00\cdot10^{-3}\) to \(0.017\), geometric factor from a drift-kinetic code | theory: collisionless limit reached slowly, offset of the order of the tokamak value. **Disagreement:** the collisionless formula of Shaing and Callen is not approached in the 1/nu regime |
| field that confines ions at rest | \(E_p= \frac{1000\,T_i}{\,L_p}\) | definition | proven, [Viezzer 2013](https://doi.org/10.1088/0029-5515/53/5/053005) | exact | charge 1 | nothing: term of the force balance |
| term of the force balance (tokamak) | \(v_\phi B_\theta= \,\Omega\,R\,B_\theta\) | definition | proven, common knowledge | exact |  | nothing: term of the force balance |
| term of the force balance (tokamak) | \(v_\theta B_\phi= \,v_\theta\,B\) | definition | proven, common knowledge | exact |  | nothing: term of the force balance |
| radial force balance of the ions (tokamak) | \(E_r= v_\phi B_\theta-v_\theta B_\phi-E_p\) | constraint | proven, [Viezzer 2013](https://doi.org/10.1088/0029-5515/53/5/053005) | 1 % | slower than the sound speed, momentum sources small | experiment: a small difference of large terms at low rotation |
| field well at the edge of the H-mode (tokamak) | \(E_r= \,E_p\) | causal | empirical, [Viezzer 2013b](https://doi.org/10.1088/0029-5515/54/1/012003), [Viezzer 2014](https://doi.org/10.1088/0741-3335/56/7/075018), [deGrassie 2015](https://doi.org/10.1063/1.4928558) | 20 % | \(\nu_*\) \(1.2\) to \(12\), magnitude, directed inward, toroidal flow small | experiment: tested at medium and high collisionality only |
| neoclassical poloidal flow, banana regime (tokamak) | \(v_\theta= \frac{1170\,T_i}{\,B\,L_{Ti}}\) | causal | derived, [Crombe 2005](https://doi.org/10.1103/PhysRevLett.95.155003) against, [Grierson 2013](https://doi.org/10.1088/0029-5515/53/6/063010) against, [Chrystal 2014](https://doi.org/10.1063/1.4887296) against, [Bell 2010](https://doi.org/10.1063/1.3478571), [Viezzer 2013b](https://doi.org/10.1088/0029-5515/54/1/012003) | factor 10 | \(\nu_*\) \(0\) to \(0.1\), coefficient 1.17 at small inverse aspect ratio, -0.5 in the plateau and -2.1 in the Pfirsch-Schluter regime | experiment: measured speeds up to ten times larger in transport barriers. **Disagreement:** JET transport barriers a factor 10 above, DIII-D core above, NSTX near or below, edge of ASDEX Upgrade in agreement |
| definition (tokamak) | \(\omega_E= \frac{\,E_r}{\,R\,B_\theta}\) | definition | definition | exact |  | nothing: definition |
| ambipolar field with ions in the sqrt(nu) regime (stellarator) | \(E_r= \frac{1100\,T_i}{\,L_p}\) | causal | derived, [Pablant 2020](https://doi.org/10.1088/1741-4326/ab6ea8) | 20 % | \(n\) \(4.00\cdot10^{19}\) to \(1.50\cdot10^{20}\), magnitude, directed inward. Factor 1 for the density and 1.25 for the temperature gradient | theory: root and transition need a global calculation where two solutions exist |
| ambipolar field with electrons in the 1/nu regime (stellarator) | \(E_r= \frac{2250\,T_e}{\,L_p}\) | causal | derived, [Pablant 2018](https://doi.org/10.1063/1.4999842), [Wilcox 2016](https://doi.org/10.1088/0029-5515/56/3/036002) against | factor 2 | directed outward, upper estimate. Factor 1 for the density and 3.5 for the temperature gradient | theory: the position of the root transition is not local. **Disagreement:** edge of HSX deviates from the calculated field |
| field in the plasma from the vacuum field | \(\delta B/B= \,\delta B_{vac}/B\,A_p\) | definition | definition | exact |  | theory: the factor comes from the plasma response, above 1 near the stability limit, below 1 at shielded resonances |
| field change seen by a displaced flux surface (tokamak) | \(\delta B/B= \frac{\,\xi}{\,R}\) | causal | derived, [Li 2019](https://doi.org/10.1063/1.5098526), [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007) | 20 % | field ~ 1/R, displacement along R, the field at fixed position neglected | experiment: the displacement is measured at few places |
| 1/nu regime (tokamak) | \(t_{NTV}= 0.87\,p\,\tau_i\,{\epsilon}^{1.5}\,{n}^{2}\,{\delta B/B}^{2}\,\Omega-\Omega_*\) | causal | derived, [Sun 2010](https://doi.org/10.1088/0741-3335/52/10/105007) against, [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007) against, [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007) against, [Sun 2012](https://doi.org/10.1088/0029-5515/52/8/083007), [Li 2019](https://doi.org/10.1063/1.5098526) against, [Zhu 2006](https://doi.org/10.1103/PhysRevLett.96.225002), [Logan 2016](https://doi.org/10.1088/0029-5515/56/3/036008), [Frassinetti 2015](https://doi.org/10.1088/0029-5515/55/11/112003), [Kim 2012](https://doi.org/10.1063/1.4740511), [Martitsch 2016](https://doi.org/10.1088/0741-3335/58/7/074007) | factor 10 | \(\nu_*\) \(0.01\) to \(0.3\), slow ExB rotation, n omega_E below the effective collision frequency nu/epsilon. Coefficient 1.74 for the ion pressure times a geometric integral of order 1 | inputs: the field in the plasma enters squared and is not measured. **Disagreement:** JET with the vacuum field a factor 4 above the observed torque in one analysis, a factor 10 in another |
| sqrt(nu) regime (tokamak) | \(t_{NTV}\propto \frac{\,p\,{n}^{0.5}\,{\delta B/B}^{2}\,\Omega-\Omega_*}{\,{\tau_i}^{0.5}\,{\omega_E}^{1.5}}\) | causal | derived, [Sun 2010](https://doi.org/10.1088/0741-3335/52/10/105007) against, [Satake 2011](https://doi.org/10.1103/PhysRevLett.107.055001) | factor 10 | \(\nu_*\) \(1.00\cdot10^{-3}\) to \(0.1\), fast ExB rotation, coefficient from a code | inputs: field squared and electric field to the power -1.5. **Disagreement:** JET a factor 10 below the observed torque, even with the displaced field |
| superbanana plateau, resonance of ExB and magnetic precession (tokamak) | \(t_{NTV}\propto \frac{\,p\,{\epsilon}^{0.5}\,n\,{\delta B/B}^{2}\,\Omega-\Omega_*}{\,\omega_d}\) | causal | derived, [Matsuoka 2017](https://doi.org/10.1063/1.5008285) against, [Albert 2016](https://doi.org/10.1063/1.4961084), [Park 2013](https://doi.org/10.1103/PhysRevLett.111.095002), [Cole 2011](https://doi.org/10.1103/PhysRevLett.106.225002) | factor 10 | ExB rotation comparable with the magnetic precession, thin orbits | theory: wide orbits weaken the resonance. **Disagreement:** global calculations find a torque that depends on collisions where the local theory predicts none |
| nu regime of detrapping and superbananas (tokamak) | \(t_{NTV}\propto \frac{\,p}{\,\tau_i}\) | causal | derived, [Shaing 2008](https://doi.org/10.1088/0741-3335/51/3/035004), [Shaing 2009](https://doi.org/10.1088/0741-3335/51/5/055003) | factor 10 | collisions slower than the superbanana motion, dependence on the field weaker than quadratic | theory: depends on the unknown width of thin layers in pitch angle |
| torque from the mean torque density (tokamak) | \(T_{NTV}= \,t_{NTV}\,V\) | definition | definition | exact |  | nothing: definition of the volume average |
| offset in the 1/nu regime (tokamak) | \(\Omega_*= \frac{3500\,T_i}{\,B_\theta\,R\,L_{Ti}}\) | causal | derived, [Garofalo 2008](https://doi.org/10.1103/PhysRevLett.101.195005), [Yan 2021](https://doi.org/10.1063/5.0056610), [Cole 2008](https://doi.org/10.1063/1.2838241) | factor 2 | \(\nu_*\) \(0.01\) to \(0.3\), derived 3.67 with collisions ~ v^-3, 3.5 in the literature with the full deflection frequency | theory: coefficient between 0.5 and 3.5 in different regimes, electrons may reverse it |
| rotation relative to the offset (tokamak) | \(\Omega-\Omega_*= \Omega+\Omega_*\) | definition | definition | exact | rotation positive along, offset positive against the current | nothing: definition |
| sum of torques (tokamak) | \(T= T_{NBI}+T_{int}-T_{NTV}\) | constraint | proven, common knowledge | 1 % |  | inputs: neutral drag, ripple losses and electromagnetic torque at resonances are missing in most balances |
| moment of inertia | \(I= \,n\,m_p\,M\,V\,{R}^{2}\) | definition | definition | exact |  | nothing: definition with volume averages |
| steady rotation from torque and momentum confinement (tokamak) | \(\Omega= \frac{\,T\,\tau_\phi}{\,I}\) | constraint | proven, common knowledge, [Salmi 2011](https://doi.org/10.1088/0741-3335/53/8/085005) | 5 % | steady state, rotation without beam torque needs the intrinsic torque | inputs: momentum confinement time is defined by this equation, profiles and pinch are averaged |
| momentum confined as long as energy (tokamak) | \(\tau_\phi= \,\tau_E\) | correlation | empirical, [de Vries 2008](https://doi.org/10.1088/0029-5515/48/6/065006), [Chrystal 2017](https://doi.org/10.1063/1.4978563) | factor 2 | turbulent plasmas heated by beams | experiment: residual stress and pinch cannot be separated in steady state. **Disagreement:** the ratio of the two times varies in the JET database |
| decay by diffusion (tokamak) | \(\tau_\phi= \frac{0.17\,{a}^{2}}{\,\chi_\phi}\) | causal | derived, common knowledge | factor 2 | constant diffusivity in a cylinder, 1/5.78 | theory: pinch and residual stress neglected |
| scaling in DIII-D (tokamak) | \(T_{int}\propto \frac{\,T_i\,{\nu_*}^{0.26}}{\,{\rho_*}^{1.5}}\) | correlation | empirical, [Chrystal 2017](https://doi.org/10.1063/1.4978563) | factor 10 | torque over temperature, exponent of the gyroradius -1.5 +- 0.8, of the collisionality 0.26 +- 0.04 | experiment: one device, normalisation decides the extrapolation |
| inward drive minus temperature screening (tokamak) | \(R/L_n-H R/L_T= R/L_n-0.5\,R/L_T\) | causal | derived, [Hirshman 1981](https://doi.org/10.1088/0029-5515/21/9/003), [Angioni 2021](https://doi.org/10.1088/1361-6587/abfc9a) | factor 2 | low collisionality, trace impurity, no rotation. Outward if R/L_T exceeds twice R/L_n | theory: poloidal asymmetry of heavy impurities changes the screening, even its sign |
| source-free equilibrium of the impurity (tokamak) | \(R/L_{nz}= \,Z_z\,R/L_n-H R/L_T\) | causal | derived, common knowledge | factor 2 | neoclassical transport alone | experiment: turbulence flattens the profile where it dominates |
| accumulation by an inward electric field (stellarator) | \(R/L_{nz}= \frac{1.00\cdot10^{-3}\,Z_z\,E_r\,R}{\,T_i}\) | causal | derived, [Fujita 2021](https://doi.org/10.1088/1741-4326/ac0e72) against, [Ida 2009](https://doi.org/10.1063/1.3111097) against, [Martin 2020](https://doi.org/10.1017/s0022377820000574) | factor 10 | Boltzmann relation of a trace impurity, upper bound of the peaking | theory: temperature screening, potential variation on the surface and turbulence act against it. **Disagreement:** impurity hole of LHD: hollow profile at an inward field |
| width of wide orbits in the core (tokamak) | \(w_f= \,{q}^{0.6667}\,{\rho_b}^{0.6667}\,{R}^{0.3333}\) | causal | derived, common knowledge | 20 % | orbit wider than its distance to the axis, prompt loss if the width approaches the minor radius | inputs: safety factor near the axis |
| slowing down on electrons and ions | `slowing_down_time/3*log(1 + (fast_ion_energy/critical_energy)^1.5)` | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 5 % | exponents and coefficient at an energy ratio of 7, alpha particles at 15 keV | theory: waves and turbulence redistribute fast ions before they are slow |
| condition for local ripple wells (tokamak) | \(\alpha_r= \frac{\,\epsilon}{\,N\,q\,\delta}\) | causal | proven, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 5 % | at the midplane angle of 90 degrees, wells exist where the parameter times the sine of the poloidal angle is below 1 | nothing: geometry |
| overlap of ripple resonances of banana orbits (tokamak) | \(\delta_s= \frac{0.1796\,{\epsilon}^{1.5}}{\,{N}^{1.5}\,{q}^{1.5}\,\rho_b\,q^{\prime}}\) | causal | derived, [Redi 1995](https://doi.org/10.1088/0029-5515/35/12/i11), [Zweben 1998](https://doi.org/10.1088/0029-5515/38/5/308) against | factor 2 | coefficient pi^-1.5, banana tips above and below the axis | theory: a threshold in one pitch angle replaces the map of orbits. **Disagreement:** dependence of the TFTR losses on q(r) not explained by the orbit code |
| losses grow with the ripple above the threshold (tokamak) | \(f_L\propto \frac{\,\delta}{\,\delta_s}\) | correlation | assumed, [Redi 1995](https://doi.org/10.1088/0029-5515/35/12/i11) | factor 10 | order only, collisions add to the loss | theory: exponent assumed, the lost fraction needs orbits and the wall |
| losses fall with alignment of the second invariant (stellarator) | \(f_L\propto \,\Gamma_c\) | correlation | simulated, [Bader 2021](https://doi.org/10.1088/1741-4326/ac2991), [Velasco 2021](https://doi.org/10.1088/1741-4326/ac2994), [Albert 2023](https://doi.org/10.1017/S0022377823000351) | factor 10 | nine configurations scaled to one reactor size | theory: exponent assumed, only the ranking of configurations is known. **Disagreement:** losses by chaotic orbits are not contained in the bounce average |
| orbit width over gradient length (tokamak) | \(w/L= \frac{\,w_b}{\,L_{Ti}}\) | definition | definition | exact |  | nothing: definition |
| excursion of ripple-trapped ions over gradient length (stellarator) | \(w/L= \frac{\,\Delta_h}{\,L_{Ti}}\) | definition | definition | exact |  | nothing: definition |
| error of local transport | \(\delta_{nl}\propto \,w/L\) | causal | assumed, common knowledge, [Satake 2002](https://doi.org/10.1063/1.1499952), [Buller 2017](https://doi.org/10.1088/1361-6587/aa7e5c), [Shaing 2000](https://doi.org/10.1063/1.1322560) against | unknown | sign differs: heat flux near the axis falls, flux at the edge shifts outward | theory: exponent assumed, no published law covers axis, edge and root transitions |
| quasilinear transport along a stochastic field | \(\chi_{st}= 3.142\,q\,R\,v_{Te}\,{\delta B/B}^{2}\) | causal | derived, [Kolesnikov 2011](https://doi.org/10.1063/1.3534009) against | factor 10 | overlapping islands, collisionless electrons, no electric field | inputs: resonant field in the plasma squared, shielding decides whether the field is stochastic at all. **Disagreement:** kinetic calculations with their electric field differ substantially from the quasilinear value |
