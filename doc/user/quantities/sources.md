---
title: Basic parameters, fusion power, heating and technology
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
    debye_length["electron Debye length"]:::firm
    debye_number["electrons in a Debye sphere"]:::firm
    electron_plasma_frequency["electron plasma angular frequency"]:::firm
    electron_cyclotron_frequency["electron cyclotron angular frequency on axis"]:::firm
    ion_cyclotron_frequency["ion cyclotron angular frequency on axis"]:::firm
    normalized_gyroradius["gyroradius over minor radius"]:::firm
    pressure["plasma pressure"]:::firm
    energy_density["thermal energy density"]:::firm
    aspect_ratio["aspect ratio"]:::firm
    volume["plasma volume"]:::firm
    surface_area["plasma surface"]:::firm
    fuel_fraction["deuterium and tritium density over electron density"]:::firm
    impurity_electrons["charge density of the impurity over electron density"]:::firm
    impurity_charge_square["impurity density times squared charge over electron density"]:::firm
    effective_charge["effective ion charge"]:::firm
    pressure_profile_factor["mean square over squared mean of the pressure"]:::fair
    burn_temperature["ion temperature averaged with the squared pressure"]:::fair
    fusion_reactivity["reactivity of D-T in a Maxwellian plasma"]:::firm
    reactivity_slope["reactivity over the squared temperature"]:::firm
    alpha_energy["birth energy of the alpha particle"]:::firm
    fusion_power_density["fusion power per volume"]:::firm
    fusion_power["fusion power"]:::fair
    alpha_power["fusion power in alpha particles"]:::firm
    neutron_power["fusion power in neutrons"]:::firm
    alpha_heating_power["power that alpha particles deposit in the plasma"]:::firm
    fusion_gain["fusion power over external heating power"]:::firm
    heating_power["power that heats the plasma"]:::firm
    lawson_parameter["density times energy confinement time"]:::firm
    triple_product_required["density times temperature times confinement time needed for the gain Q"]:::fair
    alpha_power_fraction["alpha heating over total heating"]:::firm
    loss_exponent["exponent of the power loss in the stored energy"]:::fair
    reactivity_exponent["exponent of the temperature in the reactivity"]:::firm
    alpha_response["relative rise of the alpha heating with the stored energy over total heating"]:::fair
    burn_stability["rise of the losses over rise of the alpha heating with the stored energy"]:::fair
    fast_ion_speed["speed of the fast ion"]:::firm
    fast_ion_energy_ratio["birth energy of fast ions over critical energy"]:::firm
    fast_ion_heat_to_ions["share of the fast ion power that heats ions"]:::fair
    fast_ion_pressure["pressure of the slowing down fast ions"]:::sand
    fast_ion_beta["beta of the fast ions"]:::firm
    fast_pressure_ratio["alpha pressure over thermal pressure"]:::sand
    alfven_mach["fast ion speed over Alfven speed"]:::firm
    tae_frequency["frequency of the toroidal Alfven eigenmode"]:::firm
    tae_drive["linear drive of the mode by fast ions over its frequency"]:::sand
    tae_mode_number["toroidal number of the most unstable mode"]:::sand
    alpha_confined_fraction["share of the alpha power that stays in the plasma"]:::firm
    fast_ion_loss_fraction["lost fraction of the fast-ion energy"]:::sand
    bremsstrahlung_power["bremsstrahlung power"]:::firm
    bremsstrahlung_fraction["bremsstrahlung over alpha power"]:::fair
    line_radiation_power["line and recombination power inside the separatrix"]:::sand
    synchrotron_power["synchrotron power lost to the wall"]:::fair
    core_radiation_power["radiated power inside the separatrix"]:::firm
    beam_stopping_cross_section["effective cross section for ionisation of beam atoms"]:::fair
    beam_penetration["penetration depth of the beam"]:::firm
    beam_optical_thickness["density times cross section times path of the beam"]:::firm
    shine_through["share of the beam that crosses the plasma"]:::fair
    beam_torque["torque of neutral beams"]:::firm
    beam_particle_source["fast atoms per time"]:::firm
    driven_current["current driven by beams and waves"]:::firm
    current_drive_efficiency["density times radius times driven current over power"]:::firm
    eccd_figure_of_merit["normalised efficiency of electron cyclotron current drive"]:::fair
    cutoff_density["highest electron density for electron cyclotron heating"]:::firm
    ec_optical_depth["optical depth of the plasma for electron cyclotron waves"]:::fair
    plasma_resistance["resistance of the plasma ring"]:::fair
    noninductive_current["bootstrap and driven current"]:::firm
    inductive_current["current driven by the transformer"]:::firm
    noninductive_fraction["share of the current without transformer"]:::firm
    loop_voltage["loop voltage in the flat top"]:::firm
    ohmic_power["ohmic heating power"]:::firm
    plasma_inductance["self inductance of the plasma ring"]:::fair
    inductive_flux["flux for the magnetic energy of the current"]:::firm
    resistive_flux["flux lost in the resistance during current rise"]:::fair
    burn_flux["flux left for the flat top"]:::firm
    flat_top_time["length of the flat top"]:::firm
    coil_current_total["sum of the toroidal field coil currents times turns"]:::firm
    coil_peak_field["highest field at the conductor"]:::firm
    magnetic_pressure["magnetic pressure at the conductor"]:::firm
    coil_stress["peak stress in the coil structure"]:::sand
    magnet_energy["energy stored in the coils"]:::fair
    structure_mass["mass of the coil structure"]:::sand
    coil_distance["distance of coils and plasma edge"]:::fair
    coil_harmonic_ratio["field harmonic at the plasma over that at the coil"]:::fair
    major_radius["major radius"]:::sand
    neutron_wall_load["mean neutron power per first wall area"]:::firm
    neutron_peak_load["largest neutron power per first wall area"]:::fair
    wall_damage_rate["displacements per atom in steel per year of full power"]:::fair
    tritium_consumption["burnt tritium mass per time"]:::firm
    tritium_burnup["burnt over injected tritium"]:::sand
    tritium_startup_inventory["tritium needed to start a plant"]:::sand
    tritium_breeding_ratio["tritium atoms bred per burnt one"]:::firm
    thermal_power["heat delivered to the power cycle"]:::firm
    gross_electric_power["electric power of the generator"]:::firm
    heating_electric_power["electric power for heating and current drive"]:::firm
    balance_of_plant_power["electric power for pumps, cryogenics and buildings"]:::sand
    recirculating_power["electric power used in the plant"]:::firm
    net_electric_power["electric power to the grid"]:::firm
    recirculating_fraction["used over generated electric power"]:::firm
    central_beta["thermal beta on axis"]:::firm
    alpha_beta_gradient["largest value of the gradient -r d beta_alpha/dr"]:::sand
    alpha_gradient_critical["gradient -r d beta_alpha/dr at which Alfven modes start to grow"]:::sand
    alpha_gradient_ratio["classical gradient of the alpha pressure over the critical one"]:::firm
    alpha_redistributed_fraction["share of the alpha particles moved out of the inner half radius"]:::sand
    alfven_mode_amplitude["saturated radial field of an Alfven eigenmode over B"]:::sand
    fast_energy_over_te["fast ion energy over electron temperature"]:::firm
    alpha_diffusivity_ratio["alpha diffusivity by drift waves over the heat diffusivity"]:::sand
    alpha_diffusivity["diffusivity of alpha particles in drift waves"]:::firm
    null_connection_length["length of the field line from the null to the wall"]:::sand
    breakdown_field["toroidal electric field for a Townsend avalanche"]:::sand
    breakdown_field_minimum["lowest breakdown field at the best pressure"]:::sand
    breakdown_voltage["loop voltage for a Townsend avalanche"]:::firm
    burnthrough_power["auxiliary power that carries the plasma through the radiation of light impurities"]:::sand
    preionisation_power["electron cyclotron power for ionisation before the loop voltage"]:::sand
    startup_delay["time from the start of the microwaves to the plasma"]:::sand
    electron_temperature["electron temperature"]:::input
    electron_temperature -->|"0.5"| debye_length
    density["electron density"]:::input
    density -->|"-0.5"| debye_length
    density -->|"1"| debye_number
    debye_length -->|"3"| debye_number
    density -->|"0.5"| electron_plasma_frequency
    magnetic_field["magnetic field on axis"]:::input
    magnetic_field -->|"1"| electron_cyclotron_frequency
    magnetic_field -->|"1"| ion_cyclotron_frequency
    ion_mass["mean ion mass"]:::input
    ion_mass -->|"-1"| ion_cyclotron_frequency
    ion_gyroradius["thermal ion gyroradius"]:::input
    ion_gyroradius -->|"1"| normalized_gyroradius
    minor_radius["minor radius"]:::input
    minor_radius -->|"-1"| normalized_gyroradius
    density -->|"1"| pressure
    electron_temperature -->|"0.5"| pressure
    ion_temperature["ion temperature"]:::input
    ion_temperature -->|"0.5"| pressure
    pressure -->|"1"| energy_density
    major_radius -->|"1"| aspect_ratio
    minor_radius -->|"-1"| aspect_ratio
    major_radius -->|"1"| volume
    minor_radius -->|"2"| volume
    elongation["elongation"]:::input
    elongation -->|"1"| volume
    major_radius -->|"1"| volume
    minor_radius -->|"2"| volume
    major_radius -->|"1"| surface_area
    minor_radius -->|"1"| surface_area
    elongation -->|"0.743"| surface_area
    major_radius -->|"1"| surface_area
    minor_radius -->|"1"| surface_area
    helium_concentration["helium ash density over electron density"]:::input
    helium_concentration -->|"+"| fuel_fraction
    impurity_electrons -->|"+"| fuel_fraction
    impurity_concentration["impurity density over electron density"]:::input
    impurity_concentration -->|"1"| impurity_electrons
    impurity_charge["charge number of the impurity"]:::input
    impurity_charge -->|"1"| impurity_electrons
    impurity_concentration -->|"1"| impurity_charge_square
    impurity_charge -->|"2"| impurity_charge_square
    fuel_fraction -->|"+"| effective_charge
    helium_concentration -->|"+"| effective_charge
    impurity_charge_square -->|"+"| effective_charge
    pressure_peaking["central over volume averaged pressure"]:::input
    pressure_peaking -->|"0.75"| pressure_profile_factor
    ion_temperature -->|"1"| burn_temperature
    burn_temperature -->|"1.953"| fusion_reactivity
    fusion_reactivity -->|"1"| reactivity_slope
    burn_temperature -->|"-2"| reactivity_slope
    fusion_energy["energy of one D-T reaction"]:::input
    fusion_energy -->|"1"| alpha_energy
    density -->|"2"| fusion_power_density
    fuel_fraction -->|"2"| fusion_power_density
    fusion_reactivity -->|"1"| fusion_power_density
    fusion_energy -->|"1"| fusion_power_density
    reactivity_slope -->|"1"| fusion_power
    fusion_energy -->|"1"| fusion_power
    fuel_fraction -->|"2"| fusion_power
    pressure_profile_factor -->|"1"| fusion_power
    pressure -->|"2"| fusion_power
    volume -->|"1"| fusion_power
    fusion_power -->|"1"| alpha_power
    fusion_power -->|"1"| neutron_power
    alpha_power -->|"1"| alpha_heating_power
    alpha_confined_fraction -->|"1"| alpha_heating_power
    fusion_power -->|"1"| fusion_gain
    auxiliary_power["external heating power absorbed by the plasma"]:::input
    auxiliary_power -->|"-1"| fusion_gain
    alpha_heating_power -->|"+"| heating_power
    auxiliary_power -->|"+"| heating_power
    ohmic_power -->|"+"| heating_power
    alpha_heating_power -->|"+"| heating_power
    auxiliary_power -->|"+"| heating_power
    density -->|"1"| lawson_parameter
    confinement_time["energy confinement time"]:::input
    confinement_time -->|"1"| lawson_parameter
    reactivity_slope -->|"-1"| triple_product_required
    alpha_energy -->|"-1"| triple_product_required
    fuel_fraction -->|"-2"| triple_product_required
    fusion_gain -->|"0.3333"| triple_product_required
    alpha_heating_power -->|"1"| alpha_power_fraction
    heating_power -->|"-1"| alpha_power_fraction
    burn_temperature -->|"-0.8982"| reactivity_exponent
    alpha_power_fraction -->|"1"| alpha_response
    reactivity_exponent -->|"1"| alpha_response
    loss_exponent -->|"1"| burn_stability
    alpha_response -->|"-1"| burn_stability
    fast_ion_energy["birth energy of fast ions"]:::input
    fast_ion_energy -->|"0.5"| fast_ion_speed
    fast_ion_mass["fast ion mass number"]:::input
    fast_ion_mass -->|"-0.5"| fast_ion_speed
    fast_ion_energy -->|"1"| fast_ion_energy_ratio
    critical_energy["energy at which electrons and ions slow a fast ion equally"]:::input
    critical_energy -->|"-1"| fast_ion_energy_ratio
    fast_ion_energy_ratio -->|"-0.7041"| fast_ion_heat_to_ions
    fusion_power_density -->|"1"| fast_ion_pressure
    alpha_energy -->|"1"| fast_ion_pressure
    fusion_energy -->|"-1"| fast_ion_pressure
    slowing_down_time["slowing-down time on electrons"]:::input
    slowing_down_time -->|"1"| fast_ion_pressure
    fast_ion_pressure -->|"1"| fast_ion_beta
    magnetic_field -->|"-2"| fast_ion_beta
    electron_temperature -->|"2.5"| fast_pressure_ratio
    fuel_fraction -->|"2"| fast_pressure_ratio
    fast_ion_speed -->|"1"| alfven_mach
    alfven_speed["Alfven speed"]:::input
    alfven_speed -->|"-1"| alfven_mach
    alfven_speed -->|"1"| tae_frequency
    core_safety_factor["safety factor in the inner half of the plasma"]:::input
    core_safety_factor -->|"-1"| tae_frequency
    major_radius -->|"-1"| tae_frequency
    alfven_speed -->|"1"| tae_frequency
    rotational_transform["rotational transform over 2 pi"]:::input
    rotational_transform -->|"1"| tae_frequency
    major_radius -->|"-1"| tae_frequency
    core_safety_factor -->|"2"| tae_drive
    fast_ion_beta -->|"1"| tae_drive
    minor_radius -->|"1"| tae_mode_number
    core_safety_factor -->|"-2"| tae_mode_number
    fast_ion_gyroradius["gyroradius of fast ions at birth"]:::input
    fast_ion_gyroradius -->|"-1"| tae_mode_number
    fast_ion_loss_fraction -->|"+"| alpha_confined_fraction
    effective_charge -->|"1"| bremsstrahlung_power
    density -->|"2"| bremsstrahlung_power
    electron_temperature -->|"0.5"| bremsstrahlung_power
    volume -->|"1"| bremsstrahlung_power
    effective_charge -->|"1"| bremsstrahlung_fraction
    electron_temperature -->|"-1.5"| bremsstrahlung_fraction
    fuel_fraction -->|"-2"| bremsstrahlung_fraction
    density -->|"2"| line_radiation_power
    impurity_concentration -->|"1"| line_radiation_power
    cooling_factor["radiated power per electron and impurity ion"]:::input
    cooling_factor -->|"1"| line_radiation_power
    volume -->|"1"| line_radiation_power
    major_radius -->|"0.841"| synchrotron_power
    minor_radius -->|"1.59"| synchrotron_power
    elongation -->|"0.79"| synchrotron_power
    magnetic_field -->|"2.57"| synchrotron_power
    density -->|"0.427"| synchrotron_power
    electron_temperature -->|"2.5"| synchrotron_power
    wall_absorption["one minus the wall reflection of cyclotron waves"]:::input
    wall_absorption -->|"0.573"| synchrotron_power
    major_radius -->|"0.997"| synchrotron_power
    minor_radius -->|"1.4"| synchrotron_power
    magnetic_field -->|"2.6"| synchrotron_power
    density -->|"0.402"| synchrotron_power
    electron_temperature -->|"2.16"| synchrotron_power
    wall_absorption -->|"0.598"| synchrotron_power
    bremsstrahlung_power -->|"+"| core_radiation_power
    line_radiation_power -->|"+"| core_radiation_power
    synchrotron_power -->|"+"| core_radiation_power
    fast_ion_energy -->|"-0.645"| beam_stopping_cross_section
    fast_ion_mass -->|"0.645"| beam_stopping_cross_section
    density -->|"-1"| beam_penetration
    beam_stopping_cross_section -->|"-1"| beam_penetration
    density -->|"1"| beam_optical_thickness
    beam_stopping_cross_section -->|"1"| beam_optical_thickness
    beam_path_length["path of the beam through the plasma"]:::input
    beam_path_length -->|"1"| beam_optical_thickness
    beam_optical_thickness -->|"-3"| shine_through
    beam_power["injected neutral beam power"]:::input
    beam_power -->|"1"| beam_torque
    beam_tangency_radius["tangency radius of the beam"]:::input
    beam_tangency_radius -->|"1"| beam_torque
    fast_ion_mass -->|"0.5"| beam_torque
    fast_ion_energy -->|"-0.5"| beam_torque
    beam_power -->|"1"| beam_particle_source
    fast_ion_energy -->|"-1"| beam_particle_source
    current_drive_efficiency -->|"1"| driven_current
    current_drive_power["power used for current drive"]:::input
    current_drive_power -->|"1"| driven_current
    density -->|"-1"| driven_current
    major_radius -->|"-1"| driven_current
    eccd_figure_of_merit -->|"1"| current_drive_efficiency
    electron_temperature -->|"1"| current_drive_efficiency
    effective_charge -->|"-0.5"| eccd_figure_of_merit
    magnetic_field -->|"2"| cutoff_density
    density -->|"1"| ec_optical_depth
    electron_temperature -->|"1"| ec_optical_depth
    major_radius -->|"1"| ec_optical_depth
    magnetic_field -->|"-1"| ec_optical_depth
    resistivity["parallel resistivity"]:::input
    resistivity -->|"1"| plasma_resistance
    major_radius -->|"1"| plasma_resistance
    minor_radius -->|"-2"| plasma_resistance
    elongation -->|"-1"| plasma_resistance
    bootstrap_current["bootstrap current"]:::input
    bootstrap_current -->|"+"| noninductive_current
    driven_current -->|"+"| noninductive_current
    plasma_current["plasma current"]:::input
    plasma_current -->|"+"| inductive_current
    noninductive_current -->|"+"| inductive_current
    noninductive_current -->|"1"| noninductive_fraction
    plasma_current -->|"-1"| noninductive_fraction
    plasma_resistance -->|"1"| loop_voltage
    inductive_current -->|"1"| loop_voltage
    loop_voltage -->|"1"| ohmic_power
    plasma_current -->|"1"| ohmic_power
    major_radius -->|"1"| plasma_inductance
    aspect_ratio -->|"0.611"| plasma_inductance
    internal_inductance["normalised internal inductance"]:::input
    internal_inductance -->|"0.26"| plasma_inductance
    plasma_inductance -->|"1"| inductive_flux
    plasma_current -->|"1"| inductive_flux
    major_radius -->|"1"| resistive_flux
    plasma_current -->|"1"| resistive_flux
    flux_swing["flux that the central solenoid and the vertical field provide"]:::input
    flux_swing -->|"+"| burn_flux
    inductive_flux -->|"+"| burn_flux
    resistive_flux -->|"+"| burn_flux
    burn_flux -->|"1"| flat_top_time
    loop_voltage -->|"-1"| flat_top_time
    major_radius -->|"1"| coil_current_total
    magnetic_field -->|"1"| coil_current_total
    major_radius -->|"1"| coil_current_total
    magnetic_field -->|"1"| coil_current_total
    magnetic_field -->|"1"| coil_peak_field
    major_radius -->|"-1.21"| coil_peak_field
    minor_radius -->|"0.714"| coil_peak_field
    inboard_build["distance from the plasma to the conductor on the inside"]:::input
    inboard_build -->|"0.5"| coil_peak_field
    magnetic_field -->|"1"| coil_peak_field
    coil_peak_field -->|"2"| magnetic_pressure
    magnetic_pressure -->|"1"| coil_stress
    magnetic_field -->|"2"| magnet_energy
    volume -->|"1"| magnet_energy
    magnetic_field -->|"2"| magnet_energy
    volume -->|"1"| magnet_energy
    structure_density["mass density of steel"]:::input
    structure_density -->|"1"| structure_mass
    magnet_energy -->|"1"| structure_mass
    coil_stress -->|"-1"| structure_mass
    field_gradient_length["smallest length of the field gradient on the plasma surface"]:::input
    field_gradient_length -->|"1"| coil_distance
    minor_radius -->|"2.1"| coil_harmonic_ratio
    coil_distance -->|"-2.1"| coil_harmonic_ratio
    magnetic_field -->|"-1.377"| major_radius
    neutron_power -->|"1"| neutron_wall_load
    surface_area -->|"-1"| neutron_wall_load
    neutron_power -->|"1"| neutron_wall_load
    surface_area -->|"-1"| neutron_wall_load
    neutron_wall_load -->|"1"| neutron_peak_load
    neutron_wall_load -->|"1"| neutron_peak_load
    neutron_wall_load -->|"1"| wall_damage_rate
    fusion_power -->|"1"| tritium_consumption
    fusion_energy -->|"-1"| tritium_consumption
    density -->|"1"| tritium_burnup
    fusion_reactivity -->|"1"| tritium_burnup
    tritium_residence_time["mean residence time of a tritium ion with recycling"]:::input
    tritium_residence_time -->|"1"| tritium_burnup
    fuelling_efficiency["share of the injected fuel that reaches the core"]:::input
    fuelling_efficiency -->|"1"| tritium_burnup
    fusion_power -->|"1"| tritium_startup_inventory
    tritium_burnup -->|"-1"| tritium_startup_inventory
    neutron_power -->|"+"| thermal_power
    alpha_power -->|"+"| thermal_power
    auxiliary_power -->|"+"| thermal_power
    thermal_power -->|"1"| gross_electric_power
    thermal_efficiency["gross electric power over heat"]:::input
    thermal_efficiency -->|"1"| gross_electric_power
    auxiliary_power -->|"1"| heating_electric_power
    wall_plug_efficiency["absorbed heating power over electric power"]:::input
    wall_plug_efficiency -->|"-1"| heating_electric_power
    thermal_power -->|"1"| balance_of_plant_power
    heating_electric_power -->|"+"| recirculating_power
    balance_of_plant_power -->|"+"| recirculating_power
    gross_electric_power -->|"+"| net_electric_power
    recirculating_power -->|"+"| net_electric_power
    recirculating_power -->|"1"| recirculating_fraction
    gross_electric_power -->|"-1"| recirculating_fraction
    pressure_peaking -->|"1"| central_beta
    beta["volume average of the plasma beta"]:::input
    beta -->|"1"| central_beta
    fast_pressure_ratio -->|"1"| alpha_beta_gradient
    central_beta -->|"1"| alpha_beta_gradient
    central_beta -->|"1.873"| alpha_gradient_critical
    alpha_beta_gradient -->|"1"| alpha_gradient_ratio
    alpha_gradient_critical -->|"-1"| alpha_gradient_ratio
    fast_ion_energy -->|"1"| fast_energy_over_te
    electron_temperature -->|"-1"| fast_energy_over_te
    fast_energy_over_te -->|"-0.7216"| alpha_diffusivity_ratio
    alpha_diffusivity_ratio -->|"1"| alpha_diffusivity
    heat_diffusivity["effective heat diffusivity"]:::input
    heat_diffusivity -->|"1"| alpha_diffusivity
    minor_radius -->|"1"| null_connection_length
    null_field_ratio["stray poloidal field over toroidal field in the null"]:::input
    null_field_ratio -->|"-1"| null_connection_length
    prefill_pressure["gas pressure before breakdown"]:::input
    prefill_pressure -->|"0.6336"| breakdown_field
    null_connection_length -->|"-0.3664"| breakdown_field
    null_connection_length -->|"-1"| breakdown_field_minimum
    major_radius -->|"1"| breakdown_voltage
    breakdown_field -->|"1"| breakdown_voltage
    prefill_pressure -->|"1.54"| burnthrough_power
    major_radius -->|"2"| preionisation_power
```

## Quantities

| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |
|---|---|---|---|---|---|---|
| electron Debye length | \(\lambda_D\) | m | \(1.00\cdot10^{-5}\) to \(2.00\cdot10^{-4}\) | \(1.00\cdot10^{-5}\) to \(2.00\cdot10^{-4}\) | - |  |
| electrons in a Debye sphere | \(N_D\) | 1 | \(1.00\cdot10^{6}\) to \(1.00\cdot10^{9}\) | \(1.00\cdot10^{6}\) to \(1.00\cdot10^{9}\) | - |  |
| electron plasma angular frequency | \(\omega_{pe}\) | rad s^-1 | \(1.80\cdot10^{11}\) to \(1.30\cdot10^{12}\) | \(1.80\cdot10^{11}\) to \(1.80\cdot10^{12}\) | - |  |
| electron cyclotron angular frequency on axis | \(\omega_{ce}\) | rad s^-1 | \(8.80\cdot10^{10}\) to \(2.10\cdot10^{12}\) | \(8.80\cdot10^{10}\) to \(1.60\cdot10^{12}\) | 1 % | coil currents, resonance of the heating waves |
| ion cyclotron angular frequency on axis | \(\omega_{ci}\) | rad s^-1 | \(1.60\cdot10^{7}\) to \(1.20\cdot10^{9}\) | \(1.60\cdot10^{7}\) to \(8.60\cdot10^{8}\) | - |  |
| thermal energy density | \(w\) | Pa | \(1500\) to \(1.50\cdot10^{6}\) | \(1500\) to \(1.50\cdot10^{6}\) | 20 % | profiles |
| central over volume averaged pressure | \(p_0/\langle p\rangle\) | 1 | \(1.8\) to \(4\) | \(2\) to \(5\) | 20 % | profiles |
| central over volume averaged electron temperature | \(T_0/\langle T\rangle\) | 1 | \(1.6\) to \(3\) | \(1.6\) to \(4\) | 5 % | Thomson scattering |
| ion over electron temperature | \(T_i/T_e\) | 1 | \(0.7\) to \(1.2\) | \(0.5\) to \(1\) | 5 % | charge exchange spectroscopy |
| mean square over squared mean of the pressure | \(\langle p^2\rangle/\langle p\rangle^2\) | 1 | \(1.2\) to \(2.4\) | \(1.3\) to \(2.9\) | 20 % | profiles |
| deuterium and tritium density over electron density | \(f_{DT}\) | 1 | \(0.6\) to \(1\) | \(0.6\) to \(1\) | 20 % | effective charge, helium spectroscopy, neutrons |
| impurity density over electron density | \(c_I\) | 1 | \(1.00\cdot10^{-6}\) to \(0.05\) | \(1.00\cdot10^{-6}\) to \(0.05\) | 20 % | charge exchange and X-ray spectroscopy |
| one | \(1\) | 1 | \(1\) | \(1\) | - |  |
| charge density of the impurity over electron density | \(c_IZ_I\) | 1 | \(1.00\cdot10^{-3}\) to \(0.3\) | \(1.00\cdot10^{-3}\) to \(0.3\) | - |  |
| impurity density times squared charge over electron density | \(c_IZ_I^2\) | 1 | \(0.01\) to \(3\) | \(0.01\) to \(3\) | - |  |
| ion temperature averaged with the squared pressure | \(T_b\) | keV | \(5\) to \(30\) | \(5\) to \(25\) | 20 % | neutron spectrum |
| reactivity of D-T in a Maxwellian plasma | \(\langle\sigma v\rangle\) | m^3 s^-1 | \(1.00\cdot10^{-24}\) to \(9.00\cdot10^{-22}\) | \(1.00\cdot10^{-24}\) to \(7.00\cdot10^{-22}\) | - |  |
| reactivity over the squared temperature | \(\langle\sigma v\rangle/T^2\) | m^3 s^-1 keV^-2 | \(4.00\cdot10^{-25}\) to \(1.30\cdot10^{-24}\) | \(4.00\cdot10^{-25}\) to \(1.30\cdot10^{-24}\) | - |  |
| energy of one D-T reaction | \(E_{fus}\) | MeV | \(17.59\) to \(17.59\) | \(17.59\) to \(17.59\) | 1 % | nuclear masses |
| birth energy of the alpha particle | \(E_\alpha\) | MeV | \(3.5\) to \(3.57\) | \(3.5\) to \(3.57\) | 1 % | spectrometer |
| fusion power per volume | \(p_{fus}\) | W m^-3 | \(1\) to \(1.00\cdot10^{8}\) | \(1\) to \(1.00\cdot10^{8}\) | 5 % | neutron cameras |
| fusion power in alpha particles | \(P_\alpha\) | MW | \(0\) to \(600\) | \(0\) to \(600\) | 5 % | neutron counters |
| fusion power in neutrons | \(P_n\) | MW | \(0\) to \(2400\) | \(0\) to \(2400\) | 5 % | neutron counters |
| power that alpha particles deposit in the plasma | \(P_{\alpha,h}\) | MW | \(0\) to \(600\) | \(0\) to \(600\) | factor 2 | electron temperature after the beams are switched off |
| share of the alpha power that stays in the plasma | \(f_\alpha\) | 1 | \(0.9\) to \(1\) | \(0.7\) to \(1\) | - |  |
| external heating power absorbed by the plasma | \(P_{aux}\) | MW | \(0.5\) to \(150\) | \(0.5\) to \(100\) | 5 % | beam calorimetry, modulation of the power |
| fusion power over external heating power | \(Q\) | 1 | \(0.01\) to \(50\) | \(0.01\) to \(100\) | 5 % | neutron counters, calorimetry |
| density times temperature times confinement time needed for the gain Q | \((nT\tau_E)_Q\) | m^-3 keV s | \(1.00\cdot10^{20}\) to \(8.00\cdot10^{21}\) | \(1.00\cdot10^{20}\) to \(8.00\cdot10^{21}\) | - |  |
| density times energy confinement time | \(n\tau_E\) | m^-3 s | \(1.00\cdot10^{17}\) to \(1.00\cdot10^{21}\) | \(1.00\cdot10^{17}\) to \(1.00\cdot10^{21}\) | 20 % | profiles and power balance |
| alpha heating over total heating | \(f_h\) | 1 | \(2.00\cdot10^{-3}\) to \(1\) | \(2.00\cdot10^{-3}\) to \(1\) | - |  |
| exponent of the power loss in the stored energy | \(1/(1-\alpha_P)\) | 1 | \(2\) to \(3.5\) | \(2\) to \(3\) | - |  |
| exponent of the temperature in the reactivity | \(\partial\ln\langle\sigma v\rangle/\partial\ln T\) | 1 | \(0.8\) to \(4\) | \(0.8\) to \(4\) | - |  |
| relative rise of the alpha heating with the stored energy over total heating | \(f_h\nu\) | 1 | \(2.00\cdot10^{-3}\) to \(4\) | \(2.00\cdot10^{-3}\) to \(4\) | - |  |
| rise of the losses over rise of the alpha heating with the stored energy | \(S_b\) | 1 | \(0.7\) to \(2000\) | \(0.6\) to \(2000\) | - |  |
| speed of the fast ion | \(v_f\) | m s^-1 | \(2.00\cdot10^{6}\) to \(1.35\cdot10^{7}\) | \(2.00\cdot10^{6}\) to \(1.35\cdot10^{7}\) | - |  |
| birth energy of fast ions over critical energy | \(E/E_c\) | 1 | \(0.5\) to \(30\) | \(0.5\) to \(30\) | - |  |
| share of the fast ion power that heats ions | \(G_i\) | 1 | \(0.1\) to \(0.9\) | \(0.1\) to \(0.9\) | factor 2 | power balance |
| pressure of the slowing down fast ions | \(p_f\) | Pa | \(50\) to \(2.00\cdot10^{5}\) | \(50\) to \(2.00\cdot10^{5}\) | factor 2 | fast-ion D-alpha light, neutral particle analysers |
| beta of the fast ions | \(\beta_f\) | 1 | \(1.00\cdot10^{-4}\) to \(0.03\) | \(1.00\cdot10^{-4}\) to \(0.01\) | factor 2 | stored energy minus thermal energy |
| alpha pressure over thermal pressure | \(p_\alpha/p\) | 1 | \(1.00\cdot10^{-3}\) to \(0.35\) | \(1.00\cdot10^{-3}\) to \(0.2\) | - |  |
| fast ion speed over Alfven speed | \(v_f/v_A\) | 1 | \(0.2\) to \(4\) | \(0.2\) to \(3\) | - |  |
| frequency of the toroidal Alfven eigenmode | \(f_{TAE}\) | Hz | \(3.00\cdot10^{4}\) to \(1.00\cdot10^{6}\) | \(3.00\cdot10^{4}\) to \(1.00\cdot10^{6}\) | 1 % | magnetic probes, reflectometry |
| linear drive of the mode by fast ions over its frequency | \(\gamma_f/\omega\) | 1 | \(1.00\cdot10^{-4}\) to \(0.1\) | \(1.00\cdot10^{-4}\) to \(0.1\) | - |  |
| toroidal number of the most unstable mode | \(n_{TAE}\) | 1 | \(2\) to \(40\) | \(1\) to \(40\) | 1 % | magnetic probes |
| bremsstrahlung power | \(P_{br}\) | MW | \(1.00\cdot10^{-3}\) to \(120\) | \(1.00\cdot10^{-3}\) to \(150\) | 20 % | visible continuum, bolometers |
| line and recombination power inside the separatrix | \(P_{line}\) | MW | \(0.01\) to \(300\) | \(0.01\) to \(300\) | 20 % | bolometer tomography |
| synchrotron power lost to the wall | \(P_{syn}\) | MW | \(1.00\cdot10^{-4}\) to \(60\) | \(1.00\cdot10^{-4}\) to \(30\) | - |  |
| radiated power inside the separatrix | \(P_{rad}\) | MW | \(0.05\) to \(350\) | \(0.05\) to \(350\) | 20 % | bolometer tomography |
| radiated power per electron and impurity ion | \(L_Z\) | W m^3 | \(1.00\cdot10^{-35}\) to \(1.00\cdot10^{-30}\) | \(1.00\cdot10^{-35}\) to \(1.00\cdot10^{-30}\) | factor 2 | bolometers with known impurity density |
| one minus the wall reflection of cyclotron waves | \(1-r_w\) | 1 | \(0.05\) to \(0.5\) | \(0.05\) to \(0.5\) | - |  |
| bremsstrahlung over alpha power | \(P_{br}/P_\alpha\) | 1 | \(0.05\) to \(1\) | \(0.05\) to \(1\) | - |  |
| injected neutral beam power | \(P_b\) | MW | \(0.5\) to \(40\) | \(0.5\) to \(30\) | 5 % | calorimetry |
| effective cross section for ionisation of beam atoms | \(\sigma_s\) | m^2 | \(2.00\cdot10^{-21}\) to \(1.00\cdot10^{-19}\) | \(2.00\cdot10^{-21}\) to \(1.00\cdot10^{-19}\) | 20 % | beam emission along the beam |
| penetration depth of the beam | \(\lambda_b\) | m | \(0.1\) to \(10\) | \(0.1\) to \(10\) | 20 % | beam emission along the beam |
| path of the beam through the plasma | \(L_b\) | m | \(0.5\) to \(12\) | \(0.5\) to \(8\) | 1 % | geometry |
| density times cross section times path of the beam | \(\tau_b\) | 1 | \(0.5\) to \(10\) | \(0.5\) to \(7\) | - |  |
| share of the beam that crosses the plasma | \(f_{st}\) | 1 | \(1.00\cdot10^{-4}\) to \(0.6\) | \(1.00\cdot10^{-3}\) to \(0.6\) | 20 % | heating of the beam dump |
| tangency radius of the beam | \(R_t\) | m | \(0.3\) to \(6\) | \(0.3\) to \(6\) | 1 % | geometry |
| fast atoms per time | \(S_b\) | s^-1 | \(1.00\cdot10^{19}\) to \(3.00\cdot10^{21}\) | \(1.00\cdot10^{19}\) to \(3.00\cdot10^{21}\) | - |  |
| power used for current drive | \(P_{CD}\) | MW | \(0.5\) to \(120\) | \(0.5\) to \(10\) | 5 % | calorimetry |
| density times radius times driven current over power | \(\gamma_{CD}\) | e20 A W^-1 m^-2 | \(0.02\) to \(0.5\) | \(0.01\) to \(0.2\) | 20 % | motional Stark effect, loop voltage |
| current driven by beams and waves | \(I_{CD}\) | MA | \(0.02\) to \(10\) | \(1.00\cdot10^{-3}\) to \(0.05\) | 20 % | motional Stark effect, loop voltage |
| normalised efficiency of electron cyclotron current drive | \(\zeta_{CD}\) | 1 | \(0.05\) to \(0.5\) | \(0.05\) to \(0.5\) | 20 % | motional Stark effect |
| highest electron density for electron cyclotron heating | \(n_c\) | m^-3 | \(2.50\cdot10^{18}\) to \(2.80\cdot10^{21}\) | \(2.50\cdot10^{18}\) to \(1.60\cdot10^{21}\) | 5 % | loss of absorption |
| optical depth of the plasma for electron cyclotron waves | \(\tau_{ec}\) | 1 | - | - | - |  |
| absorbed heating power over electric power | \(\eta_{wp}\) | 1 | \(0.2\) to \(0.6\) | \(0.2\) to \(0.6\) | 5 % | electric meters |
| resistance of the plasma ring | \(R_p\) | ohm | \(1.00\cdot10^{-9}\) to \(5.00\cdot10^{-7}\) | - | 20 % | loop voltage over current |
| bootstrap and driven current | \(I_{ni}\) | MA | \(0.05\) to \(15\) | - | 20 % | equilibrium with motional Stark effect |
| current driven by the transformer | \(I_{ind}\) | MA | \(0.02\) to \(15\) | - | 20 % | loop voltage |
| share of the current without transformer | \(f_{ni}\) | 1 | \(0.1\) to \(1\) | - | 20 % | loop voltage |
| loop voltage in the flat top | \(V_{loop}\) | V | \(0.01\) to \(1\) | - | 5 % | flux loops |
| ohmic heating power | \(P_\Omega\) | MW | \(0.1\) to \(3\) | - | 5 % | loop voltage and current |
| self inductance of the plasma ring | \(L_p\) | H | \(1.00\cdot10^{-6}\) to \(2.00\cdot10^{-5}\) | - | 5 % | equilibrium reconstruction |
| flux for the magnetic energy of the current | \(\Psi_{ind}\) | Wb | \(0.1\) to \(250\) | - | 5 % | flux loops |
| flux lost in the resistance during current rise | \(\Psi_{res}\) | Wb | \(0.05\) to \(90\) | - | 20 % | flux loops |
| flux that the central solenoid and the vertical field provide | \(\Psi\) | Wb | \(1\) to \(600\) | - | 1 % | coil currents |
| flux left for the flat top | \(\Psi_b\) | Wb | \(0.3\) to \(300\) | - | 5 % | flux loops |
| length of the flat top | \(t_{ft}\) | s | \(0.5\) to \(1.00\cdot10^{4}\) | - | 1 % | clock |
| sum of the toroidal field coil currents times turns | \(NI\) | MA | \(1\) to \(400\) | \(2\) to \(800\) | 1 % | current meters |
| highest field at the conductor | \(B_{max}\) | T | \(1\) to \(25\) | \(1\) to \(25\) | 5 % | Hall probes, calculation |
| distance from the plasma to the conductor on the inside | \(\Delta_i\) | m | \(0.1\) to \(1.8\) | - | - |  |
| magnetic pressure at the conductor | \(B_{max}^2/2\mu_0\) | Pa | \(4.00\cdot10^{5}\) to \(2.50\cdot10^{8}\) | \(4.00\cdot10^{5}\) to \(2.50\cdot10^{8}\) | - |  |
| peak stress in the coil structure | \(\sigma_c\) | Pa | \(5.00\cdot10^{7}\) to \(1.00\cdot10^{9}\) | \(5.00\cdot10^{7}\) to \(1.00\cdot10^{9}\) | 20 % | strain gauges |
| energy stored in the coils | \(W_m\) | MJ | \(1\) to \(2.00\cdot10^{5}\) | \(10\) to \(2.00\cdot10^{5}\) | 5 % | inductance and current |
| mass of the coil structure | \(M_s\) | kg | \(1000\) to \(2.00\cdot10^{7}\) | \(1.00\cdot10^{4}\) to \(2.00\cdot10^{7}\) | 1 % | weight |
| mass density of steel | \(\rho_s\) | kg m^-3 | \(7900\) to \(7900\) | \(7900\) to \(7900\) | 1 % | weight |
| smallest length of the field gradient on the plasma surface | \(L_{\nabla B}\) | m | - | \(0.3\) to \(6\) | - |  |
| field harmonic at the plasma over that at the coil | \(b_m(a)/b_m(r_c)\) | 1 | \(1.00\cdot10^{-4}\) to \(1\) | \(1.00\cdot10^{-4}\) to \(1\) | - |  |
| mean neutron power per first wall area | \(q_n\) | MW m^-2 | \(0.01\) to \(3\) | \(0.01\) to \(3\) | 5 % | neutron cameras |
| largest neutron power per first wall area | \(\hat q_n\) | MW m^-2 | \(0.01\) to \(4.5\) | \(0.01\) to \(4.5\) | - |  |
| displacements per atom in steel per year of full power | \(\dot d\) | 1 | \(0.1\) to \(30\) | \(0.1\) to \(40\) | - |  |
| burnt tritium mass per time | \(\dot m_T\) | kg s^-1 | \(1.00\cdot10^{-9}\) to \(6.00\cdot10^{-6}\) | \(1.00\cdot10^{-9}\) to \(6.00\cdot10^{-6}\) | 5 % | neutron counters |
| burnt over injected tritium | \(f_b\) | 1 | \(1.00\cdot10^{-3}\) to \(0.1\) | \(1.00\cdot10^{-3}\) to \(0.1\) | 20 % | neutrons and gas balance |
| mean residence time of a tritium ion with recycling | \(\tau_T^*\) | s | \(0.1\) to \(30\) | \(0.1\) to \(30\) | factor 2 | decay after a pulse of tritium |
| share of the injected fuel that reaches the core | \(\eta_f\) | 1 | \(0.05\) to \(0.9\) | \(0.05\) to \(0.9\) | factor 2 | rise of the density after pellets |
| tritium needed to start a plant | \(m_{T,0}\) | kg | \(0.3\) to \(30\) | \(0.3\) to \(30\) | - |  |
| tritium atoms bred per burnt one | \(TBR\) | 1 | \(0.9\) to \(1.3\) | \(0.9\) to \(1.3\) | 20 % | mock-ups with 14 MeV neutrons, no reactor |
| heat delivered to the power cycle | \(P_{th}\) | MW | \(400\) to \(3600\) | \(400\) to \(3600\) | - |  |
| electric power of the generator | \(P_{gr}\) | MW | \(150\) to \(1500\) | \(150\) to \(1500\) | - |  |
| electric power for heating and current drive | \(P_{he}\) | MW | \(20\) to \(400\) | \(10\) to \(200\) | - |  |
| electric power for pumps, cryogenics and buildings | \(P_{bop}\) | MW | \(20\) to \(350\) | \(20\) to \(350\) | - |  |
| electric power used in the plant | \(P_{rec}\) | MW | \(40\) to \(600\) | \(30\) to \(500\) | - |  |
| electric power to the grid | \(P_{net}\) | MW | \(0\) to \(1200\) | \(0\) to \(1200\) | - |  |
| used over generated electric power | \(f_{rec}\) | 1 | \(0.1\) to \(0.6\) | \(0.1\) to \(0.5\) | - |  |
| gross electric power over heat | \(\eta_{th}\) | 1 | \(0.31\) to \(0.5\) | \(0.31\) to \(0.5\) | - |  |
| thermal beta on axis | \(\beta_0\) | 1 | \(0.01\) to \(0.4\) | \(0.01\) to \(0.12\) | 20 % | Thomson scattering, charge exchange |
| largest value of the gradient -r d beta_alpha/dr | \(-r\beta_\alpha'\) | 1 | \(1.00\cdot10^{-4}\) to \(0.05\) | \(1.00\cdot10^{-4}\) to \(0.05\) | - |  |
| gradient -r d beta_alpha/dr at which Alfven modes start to grow | \((-r\beta_\alpha')_c\) | 1 | \(5.00\cdot10^{-4}\) to \(0.03\) | - | factor 2 | onset of stiff fast ion transport in a power scan |
| classical gradient of the alpha pressure over the critical one | \(R_c\) | 1 | \(0.05\) to \(10\) | - | - |  |
| share of the alpha particles moved out of the inner half radius | \(f_{red}\) | 1 | \(0.01\) to \(0.4\) | - | factor 2 | neutron rate, fast-ion D-alpha light of beam ions |
| saturated radial field of an Alfven eigenmode over B | \(\delta B_r/B\) | 1 | \(1.00\cdot10^{-5}\) to \(2.00\cdot10^{-3}\) | \(1.00\cdot10^{-5}\) to \(2.00\cdot10^{-3}\) | factor 2 | cyclotron emission, reflectometry with the calculated mode structure |
| fast ion energy over electron temperature | \(E/T_e\) | 1 | \(10\) to \(1000\) | \(10\) to \(1000\) | - |  |
| alpha diffusivity by drift waves over the heat diffusivity | \(D_\alpha/\chi\) | 1 | \(0.02\) to \(0.3\) | \(0.02\) to \(0.3\) | - |  |
| diffusivity of alpha particles in drift waves | \(D_\alpha\) | m^2 s^-1 | \(5.00\cdot10^{-3}\) to \(0.5\) | \(5.00\cdot10^{-3}\) to \(0.5\) | factor 10 | fast-ion D-alpha light of beam ions |
| gas pressure before breakdown | \(p_0\) | Pa | \(1.00\cdot10^{-4}\) to \(0.02\) | \(5.00\cdot10^{-4}\) to \(0.03\) | 5 % | pressure gauge |
| stray poloidal field over toroidal field in the null | \(B_\perp/B_\phi\) | 1 | \(5.00\cdot10^{-5}\) to \(5.00\cdot10^{-3}\) | - | 20 % | magnetic probes |
| length of the field line from the null to the wall | \(L_0\) | m | \(50\) to \(1.00\cdot10^{4}\) | - | - |  |
| toroidal electric field for a Townsend avalanche | \(E_{bd}\) | V m^-1 | \(5.00\cdot10^{-3}\) to \(2\) | - | 5 % | flux loops |
| lowest breakdown field at the best pressure | \(E_{min}\) | V m^-1 | \(5.00\cdot10^{-3}\) to \(1.5\) | - | - |  |
| loop voltage for a Townsend avalanche | \(V_{bd}\) | V | \(0.1\) to \(30\) | - | 1 % | flux loops |
| auxiliary power that carries the plasma through the radiation of light impurities | \(P_{bt}\) | MW | \(0.1\) to \(12\) | - | 20 % | scan of the power at start |
| electron cyclotron power for ionisation before the loop voltage | \(P_{pre}\) | MW | \(0.05\) to \(15\) | - | 20 % | scan of the power at start |
| time from the start of the microwaves to the plasma | \(\tau_d\) | s | - | \(2.00\cdot10^{-3}\) to \(0.1\) | 5 % | stray radiation, light of hydrogen |

## Relations

| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |
|---|---|---|---|---|---|---|
| screening length of the electrons | \(\lambda_D= \frac{\,{\varepsilon_0}^{0.5}\,{T_e}^{0.5}}{\,{n}^{0.5}\,e}\) | definition | definition | exact | electron response only. With ions at the same temperature smaller by sqrt(2) | nothing: exact at the stated definition |
| electrons in a Debye sphere | \(N_D= 4.189\,n\,{\lambda_D}^{3}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| oscillation of electrons against ions | \(\omega_{pe}= \frac{\,{n}^{0.5}\,e}{\,{\varepsilon_0}^{0.5}\,{m_e}^{0.5}}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| gyration of electrons | \(\omega_{ce}= \frac{\,e\,B}{\,m_e}\) | definition | definition | exact | without the relativistic mass, 4 percent at 20 keV | nothing: exact at the stated definition |
| gyration of singly charged ions | \(\omega_{ci}= \frac{\,e\,B}{\,M\,m_p}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ion gyroradius over minor radius | \(\rho_*= \frac{\,\rho_i}{\,a}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ideal gas of electrons and ions | `n (T_e + T_i)` | definition | definition | 5 % | equal densities of electrons and ions. Local exponents at T_e = T_i | inputs: dilution and fast ions are neglected |
| three degrees of freedom | \(w= 1.5\,p\) | definition | definition | exact |  | nothing: exact at the stated definition |
| energy density times volume | \(W= 1.5\,p\,V\) | definition | definition | exact | volume averaged pressure | nothing: exact at the stated definition |
| aspect ratio | \(A= \frac{\,R}{\,a}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ellipse turned around the axis (tokamak) | \(V= 19.74\,R\,{a}^{2}\,\kappa\) | definition | definition | 5 % |  | nothing: triangularity lowers it by a few percent |
| definition of the effective minor radius (stellarator) | \(V= 19.74\,R\,{a}^{2}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| surface of the elliptic torus (tokamak) | `4 pi^2 R a sqrt((1 + kappa^2)/2)` | definition | derived, common knowledge | 5 % | local power law at elongation 1.7 | nothing: geometry of the actual boundary is known |
| circular torus of the same volume (stellarator) | \(S= 39.48\,R\,a\) | definition | derived, common knowledge | 20 % | lower bound at given volume, bumpy surfaces are larger | nothing: geometry of the actual boundary is known |
| dilution by helium and impurity | \(f_{DT}= 1-2\,c_{He}-c_IZ_I\) | constraint | proven, common knowledge | exact | quasineutrality with fully ionised helium and one impurity species that stands for the mixture | inputs: helium and impurity content of the core |
| charge density of the impurity | \(c_IZ_I= \,c_I\,Z_z\) | definition | definition | exact |  | nothing: exact at the stated definition |
| share of the impurity in the effective charge | \(c_IZ_I^2= \,c_I\,{Z_z}^{2}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| hydrogen, helium and one impurity | \(Z_{eff}= f_{DT}+4\,c_{He}+c_IZ_I^2\) | constraint | proven, common knowledge | exact | fully ionised helium and one impurity species that stands for the mixture | inputs: sources and transport of impurities are not predicted |
| gain of a peaked pressure | `P^2/(2 P - 1) with the peaking P` | constraint | derived, common knowledge | 20 % | pressure proportional to (1 - rho^2)^(P-1), local power law at peaking 2.5 | theory: profile shape is prescribed, not predicted |
| temperature where the fusion power arises | \(T_b= 1.45\,T_i\) | definition | derived, common knowledge | 20 % | T = T_0 (1-x)^a, n = n_0 (1-x)^b with x the enclosed share of the volume: T_b/T = (2a+2b+1)/(3a+2b+1) (a+b+1)/(b+1), 1.50 for a = 1, b = 0 and 1.46 for a = 1.2, b = 0.35 | inputs: temperature profile |
| fit to evaluated cross sections | `Bosch-Hale fit: C1 theta sqrt(xi/(m c^2 T^3)) exp(-3 xi)` | causal | empirical, [Bosch 1992](https://doi.org/10.1088/0029-5515/32/4/i07) | 5 % | \(T_b\) \(5\) to \(30\), Maxwellian ions. The parabola of the logarithms is within 1 percent of the fit from 5 to 30 keV, the fit holds from 0.2 to 100 keV | inputs: ion temperature |
| square law for power balances | \(\langle\sigma v\rangle= 1.10\cdot10^{-24}\,{T_b}^{2}\) | correlation | empirical, [Bosch 1992](https://doi.org/10.1088/0029-5515/32/4/i07) | 20 % | \(T_b\) \(8\) to \(22\),  | theory: a convenient power, 12 percent low at 14 keV, 13 percent high at 8 keV and 22 percent high at 25 keV |
| reactivity per squared temperature | \(\langle\sigma v\rangle/T^2= \frac{\,\langle\sigma v\rangle}{\,{T_b}^{2}}\) | definition | definition | exact | flat within 12 percent from 9 to 20 keV | nothing: exact at the stated definition |
| share of the alpha particle in the reaction energy | \(E_\alpha= 0.2013\,E_{fus}\) | constraint | derived, common knowledge | 5 % | reactants at rest. Mass ratio m_n/(m_n + m_alpha), 3.54 MeV. Relativity raises it to 3.56 MeV | nothing: exact at the stated definition |
| reactions per volume times energy | \(p_{fus}= 0.25\,{n}^{2}\,{f_{DT}}^{2}\,\langle\sigma v\rangle\,E_{fus}\) | causal | derived, common knowledge, [Stancar 2023](https://doi.org/10.1088/1741-4326/ad0310) | 5 % | equal deuterium and tritium densities, Maxwellian ions, no reactions of beam ions | inputs: temperature squared, density squared and dilution squared |
| fusion power from pressure, profile and volume | \(P_{fus}= 0.0625\,\langle\sigma v\rangle/T^2\,E_{fus}\,{f_{DT}}^{2}\,\langle p^2\rangle/\langle p\rangle^2\,{p}^{2}\,V\) | causal | derived, [Maslov 2023](https://doi.org/10.1088/1741-4326/ace2d8), [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | 20 % | T_e = T_i, volume averaged pressure, reactivity proportional to the squared temperature from 9 to 20 keV, parabolic pressure profile | inputs: temperature squared, density squared and dilution squared. **Disagreement:** in the JET record of 12.5 MW non-thermal reactions of beam ions dominate |
| fusion power from beta, field and volume | \(P_{fus}= \frac{0.0156\,\langle\sigma v\rangle/T^2\,E_{fus}\,{f_{DT}}^{2}\,\langle p^2\rangle/\langle p\rangle^2\,{\beta}^{2}\,{B}^{4}\,V}{\,{\mu_0}^{2}}\) | causal | derived, [Sarazin 2020](https://doi.org/10.1088/1741-4326/ab48a5) | 20 % | as src_fusion_power_pressure | inputs: temperature squared, density squared and dilution squared |
| EU-DEMO in five turbulence models (tokamak) | \(P_{fus}= 2527\,{H_{98}}^{4.6}\) | correlation | simulated, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | factor 2 | \(H_{98}\) \(0.89\) to \(1\), one design, scatter 25 percent around the fit | theory: turbulence model, five points only. **Disagreement:** models that all claim validation give 1.6 to 3.0 GW for the same design |
| alpha share of the fusion power | \(P_\alpha= 0.2\,P_{fus}\) | constraint | derived, common knowledge | 5 % |  | nothing: kinematics |
| neutron share of the fusion power | \(P_n= 0.8\,P_{fus}\) | constraint | derived, common knowledge | 1 % |  | nothing: kinematics |
| alpha heating after losses | \(P_{\alpha,h}= \,P_\alpha\,f_\alpha\) | causal | derived, [Kiptily 2023](https://doi.org/10.1103/physrevlett.131.075101) | 5 % |  | experiment: seen in the electrons of TFTR and JET at low gain only. **Disagreement:** no measurement in a plasma dominated by alpha heating exists |
| fusion power over external power | \(Q= \frac{\,P_{fus}}{\,P_{aux}}\) | definition | definition | exact | absorbed power, ohmic power excluded | nothing: exact at the stated definition |
| sum of the heat sources (tokamak) | \(P= P_{\alpha,h}+P_{aux}+P_\Omega\) | definition | definition | exact | radiation not subtracted | nothing: exact at the stated definition |
| heat sources less core radiation (tokamak) | \(P= P_{\alpha,h}+P_{aux}+P_\Omega-P_{rad}\) | definition | definition | exact | convention of the ITER design for the loss power in a confinement law | inputs: the laws were fitted without this subtraction |
| sum of the heat sources (stellarator) | \(P= P_{\alpha,h}+P_{aux}\) | definition | definition | exact | radiation not subtracted | nothing: exact at the stated definition |
| heating power at given gain | `P_fus (1/5 + 1/Q)` | constraint | derived, common knowledge | 1 % | all alpha particles confined, local power law at Q = 10 | nothing: power balance |
| density times confinement time | \(n\tau_E= \,n\,\tau_E\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ignition without radiation | \((nT\tau_E)_Q= \frac{12}{\,\langle\sigma v\rangle/T^2\,E_\alpha\,{f_{DT}}^{2}}\) | constraint | derived, [Wurzel 2022](https://doi.org/10.1063/5.0083990) | 20 % | flat profiles, T_e = T_i, 9 to 20 keV. Bremsstrahlung raises it by 6 percent at 15 keV in a pure plasma | inputs: dilution. theory: profiles and radiation |
| triple product for the gain Q | `12 T^2/(<sigma v> E_alpha f^2 (1 + 5/Q))` | constraint | derived, [Wurzel 2022](https://doi.org/10.1063/5.0083990) | 20 % | as src_ignition_triple_product, local power law at Q = 10 | inputs: dilution. theory: profiles and radiation |
| alpha share of the heating | \(f_h= \frac{\,P_{\alpha,h}}{\,P}\) | definition | definition, common knowledge | exact | Q/(Q + 5) without losses of alpha particles, ohmic heating and radiation | nothing: exact at the stated definition |
| power degradation 0.69 of IPB98(y,2) (tokamak) | \(1/(1-\alpha_P)= 3.226\) | correlation | empirical, common knowledge | 20 % |  | theory: whether the scaling holds with alpha heating is open |
| power degradation 0.61 of ISS04 (stellarator) | \(1/(1-\alpha_P)= 2.564\) | correlation | empirical, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 20 % |  | theory: whether the scaling holds with alpha heating is open |
| slope of the reactivity in the temperature | `d ln(sigma v)/d ln T of the Bosch-Hale fit` | constraint | derived, common knowledge | 5 % | \(T_b\) \(5\) to \(30\), Maxwellian ions. The fit is within 2 percent of the slope from 5 keV (3.6) to 30 keV (0.8) | inputs: ion temperature |
| rise of the alpha heating with the stored energy | \(f_h\nu= \,f_h\,\partial\ln\langle\sigma v\rangle/\partial\ln T\) | causal | derived, common knowledge | 20 % | fixed density, equal relative change of all temperatures, alpha particles slow down faster than the energy is lost | theory: response of density and profiles |
| thermal stability of the burn at fixed density | \(S_b= \frac{\,1/(1-\alpha_P)}{\,f_h\nu}\) | causal | derived, common knowledge | 20 % | stable above 1. Growth rate times confinement time is alpha_response - loss_exponent. Constant radiation and external heating | theory: response of transport to a change of temperature. experiment: no burning plasma |
| speed from energy | \(v_f= \frac{1.414\,{E_b}^{0.5}}{\,{A_b}^{0.5}\,{m_p}^{0.5}}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| birth energy over critical energy | \(E/E_c= \frac{\,E_b}{\,E_c}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| classical slowing down | `G = (E_c/E) int_0^(E/E_c) dy/(1 + y^1.5)` | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 20 % | \(E/E_c\) \(1\) to \(30\), no losses. The fit is within 3 percent of the integral, beams have a ratio of about 2, alpha particles 5 to 15 | experiment: anomalous slowing down and losses with Alfven modes |
| pressure of slowing down alpha particles | \(p_f= \frac{0.2563\,p_{fus}\,E_\alpha\,\tau_s}{\,E_{fus}}\) | causal | derived, common knowledge | factor 2 | isotropic, no losses. Factor 0.77 for drag on ions at 15 keV, 0.83 at 10 keV, 0.71 at 20 keV | experiment: anomalous slowing down and losses with Alfven modes |
| fast ion pressure over magnetic pressure | \(\beta_f= \frac{2\,p_f\,\mu_0}{\,{B}^{2}}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| alpha pressure over thermal pressure | \(p_\alpha/p= 1.46\cdot10^{-4}\,{T_e}^{2.5}\,{f_{DT}}^{2}\) | causal | derived, common knowledge | factor 2 | \(T_e\) \(8\) to \(20\), T_e = T_i, Coulomb logarithm 17, normalised at 15 keV, square law of the reactivity. Saturates near 0.35 above 30 keV | experiment: anomalous slowing down and losses with Alfven modes. **Disagreement:** density profile control and Alfven modes change it, transport codes agree within 15 percent of each other only for classical slowing down |
| speed ratio that decides on the resonance | \(v_f/v_A= \frac{\,v_f}{\,v_A}\) | definition | definition | exact | resonances of the toroidal eigenmode at 1 and 1/3 | nothing: exact at the stated definition |
| centre of the toroidal gap (tokamak) | \(f_{TAE}= \frac{0.0796\,v_A}{\,q_c\,R}\) | causal | derived, [Gorelenkov 2014](https://doi.org/10.1088/0029-5515/54/12/125001) | 5 % | large aspect ratio, crossing of the neighbours m and m+1 | inputs: safety factor and mass density at the position of the mode |
| centre of the toroidal gap (stellarator) | \(f_{TAE}= \frac{0.0796\,v_A\,\iota}{\,R}\) | causal | derived, [Gorelenkov 2014](https://doi.org/10.1088/0029-5515/54/12/125001) | 5 % | toroidal gap only, helical gaps lie higher | inputs: transform and mass density at the position of the mode |
| drive by the gradient of the fast ion pressure | \(\gamma_f/\omega\propto \,{q_c}^{2}\,\beta_f\) | causal | derived, [Nazikian 1997](https://doi.org/10.1103/physrevlett.78.2976), [Nazikian 1997](https://doi.org/10.1103/physrevlett.78.2976), common knowledge | factor 10 | thin passing orbits, scaling only | theory: difference of drive and damping of similar size. inputs: q profile. **Disagreement:** TFTR: stable at a central alpha beta of 0.003 in standard discharges, unstable at 0.0002 with raised central q and weak shear |
| orbit width equal to mode width | \(n_{TAE}= \frac{\,a}{\,{q_c}^{2}\,\rho_b}\) | causal | derived, [Gorelenkov 2014](https://doi.org/10.1088/0029-5515/54/12/125001) | factor 2 | order of magnitude | theory: order of magnitude of the most unstable mode |
| share that is not lost | \(f_\alpha= 1-f_L\) | definition | definition | exact |  | nothing: exact at the stated definition |
| losses predicted for ITER and SPARC (tokamak) | \(f_L= 0.02\) | correlation | simulated, [Tinguely 2026](https://doi.org/10.1088/1741-4326/aecf35), [Gorelenkov 2024](https://doi.org/10.1088/1741-4326/ad4c76), [Creely 2020](https://doi.org/10.1017/s0022377820001257), [Collins 2016](https://doi.org/10.1103/physrevlett.116.095001) | factor 2 | toroidal ripple below 0.5 percent, low amplitude of Alfven modes | experiment: no burning plasma. theory: saturation of overlapping modes with turbulence. **Disagreement:** above a critical gradient the transport in DIII-D becomes stiff, a small loss in one scenario does not transfer |
| losses of optimised reactor designs (stellarator) | \(f_L= 0.05\) | correlation | simulated, [Hegna 2025](https://doi.org/10.1017/s0022377825000364), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | factor 2 | collisional guiding centres, mostly without Alfven modes | experiment: no stellarator with alpha particles. inputs: coil ripple and beta. **Disagreement:** systems studies assume 0.8, recent optimised designs calculate above 0.985 |
| bremsstrahlung of the volume | \(P_{br}= 5.34\cdot10^{-43}\,Z_{eff}\,{n}^{2}\,{T_e}^{0.5}\,V\) | causal | derived, [Wurzel 2022](https://doi.org/10.1063/5.0083990) | 5 % | \(T_e\) \(1\) to \(20\), nonrelativistic, mean values. Profiles change it by 10 to 30 percent, relativity by 5 to 10 percent at 20 keV | inputs: effective charge and profiles |
| bremsstrahlung over alpha power | \(P_{br}/P_\alpha= \frac{3.443\,Z_{eff}}{\,{T_e}^{1.5}\,{f_{DT}}^{2}}\) | constraint | derived, [Wurzel 2022](https://doi.org/10.1063/5.0083990) | 20 % | \(T_e\) \(8\) to \(20\), flat profiles, T_e = T_i, square law of the reactivity. The exact ratio is 1 at 4.3 keV for a pure plasma | inputs: composition |
| impurity radiation | \(P_{line}= \,{n}^{2}\,c_I\,L_Z\,V\) | causal | derived, [Puetterich 2019](https://doi.org/10.1088/1741-4326/ab0384) | factor 2 | coronal equilibrium, bremsstrahlung contained in the cooling factor must not be counted twice | inputs: impurity density profile. theory: transport against ionisation equilibrium. **Disagreement:** for tungsten the number of electron configurations changes the calculated power by up to a factor of 2 |
| fit to transport of cyclotron waves (tokamak) | `Albajar fit with the wall correction of Fidone` | causal | simulated, [Albajar 2001](https://doi.org/10.1088/0029-5515/41/6/301), common knowledge | 20 % | \(T_e\) \(5\) to \(50\), \(\kappa\) \(1\) to \(2.5\), local power law for a plant with R = 9 m, B = 5.9 T, mean T_e = 13 keV, central over mean temperature 2 | inputs: wall reflection is poorly known. experiment: no reactor plasma |
| tokamak fit used for a stellarator (stellarator) | `Albajar fit with the wall correction of Fidone` | causal | assumed, common knowledge | factor 2 | local power law for R = 18 m, B = 6 T, mean T_e = 7 keV, elongation 1 | theory: field and surface of a stellarator are not in the fit. inputs: wall reflection |
| sum of the losses by radiation | \(P_{rad}= P_{br}+P_{line}+P_{syn}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ionisation of fast hydrogen atoms | \(\sigma_s= \frac{4.96\cdot10^{-19}\,{A_b}^{0.645}}{\,{E_b}^{0.645}}\) | causal | empirical, [Wesson 2004](https://openlibrary.org/isbn/0198509227), [Suzuki 1998](https://doi.org/10.1088/0741-3335/40/12/009), [Janev 1989](https://doi.org/10.1088/0029-5515/29/12/006) | 20 % | \(E_b\) \(25\) to \(1000\), power law within 6 percent of the fit of Suzuki 1998 for 25 to 1000 keV per nucleon at 5e19 m^-3, 3 keV and an effective charge of 1.5 | theory: atomic data 10 to 15 percent. inputs: effective charge, density raises it by 5 percent per factor 2. **Disagreement:** calculations without excited states miss a large part of the stopping at high density |
| mean free path of the beam | \(\lambda_b= \frac{1}{\,n\,\sigma_s}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| density times cross section times path | \(\tau_b= \,n\,\sigma_s\,L_b\) | definition | definition | exact |  | nothing: exact at the stated definition |
| attenuation along the beam | `exp(-n sigma L)` | causal | derived, [Naito 1998](https://info.fusion.ciemat.es/OCS/EPS1998/WEB/98ICPP_W/E020PR.PDF), [Spanier 2021](https://pure.mpg.de/pubman/item/item_3282133), [Lazerson 2020](https://doi.org/10.1088/1741-4326/ab8e61) | 20 % | \(\tau_b\) \(1.5\) to \(5\), one energy. The parabola in the logarithm is within 15 percent of the exponential in the range and below 1 everywhere | inputs: density profile. experiment: beam dump heating is hard to calibrate |
| momentum of the beam | \(T_{NBI}= \frac{1.414\,P_b\,R_t\,{A_b}^{0.5}\,{m_p}^{0.5}}{\,{E_b}^{0.5}}\) | causal | derived, common knowledge | 5 % | beam fully absorbed in the midplane. A stellarator without symmetry damps the flow | experiment: loss of beam ions, share of half and third energy |
| atoms per time | \(S_b= \frac{\,P_b}{\,E_b}\) | definition | definition | exact | one energy component. Half and third energy raise it | nothing: exact at the stated definition |
| current from the normalised efficiency | \(I_{CD}= \frac{\,\gamma_{CD}\,P_{CD}}{\,n\,R}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| beam current drive with central electron temperature (tokamak) | \(\gamma_{CD}= 0.011\,T_e\) | correlation | empirical, [Oikawa 2001](https://doi.org/10.1088/0029-5515/41/11/307) | 20 % | \(T_e\) \(2\) to \(13\), negative ion beams of 360 keV, temperature on axis. Saturates when the energy falls below twice the critical one | experiment: loss of beam ions with modes. inputs: effective charge |
| electron cyclotron current drive | \(\gamma_{CD}= \frac{\,\zeta_{CD}\,{\varepsilon_0}^{2}\,T_e}{\,{e}^{3}}\) | definition | definition | exact | definition of the figure of merit with the local temperature | nothing: exact at the stated definition |
| effective charge at central deposition | `0.18 * 4.8/(2 + Z_eff)` | causal | simulated, [Poli 2013](https://doi.org/10.1088/0029-5515/53/1/013011), [Luce 1999](https://doi.org/10.2172/353437) against, common knowledge | 20 % | ray tracing for reactors, local power law at Z_eff = 2. Off axis lower by trapping | inputs: effective charge, trapped particles off axis. **Disagreement:** first DIII-D data lay well above the collisionless theory near half radius, later data agree with the Fokker-Planck model with electric field |
| ion cyclotron current drive (tokamak) | `0.063 T_e/(2 + Z_eff)` | correlation | assumed, common knowledge | factor 2 | design guideline of 1989, density weighted temperature, local power law at Z_eff = 2 | experiment: coupling and parasitic absorption |
| lower hybrid current drive (tokamak) | `Ehst fit: T_e^0.77 (0.034 + 0.196 beta) g(Z_eff)` | correlation | assumed, common knowledge | factor 2 | Z_eff = 2, beta small against 0.17 | theory: spectral gap. experiment: loss of the current above a density threshold. **Disagreement:** driven current collapses at high density in several tokamaks |
| ordinary mode at the first harmonic | \(n_c= \frac{\,\varepsilon_0\,{B}^{2}}{\,m_e}\) | constraint | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 1 % | cold plasma, resonance on axis | nothing: cold plasma theory. Refraction lowers the usable density by 10 to 20 percent |
| extraordinary mode at the second harmonic | \(n_c= \frac{2\,\varepsilon_0\,{B}^{2}}{\,m_e}\) | constraint | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 1 % | perpendicular propagation, 1.2e20 m^-3 at 2.5 T | nothing: cold plasma theory. Refraction lowers the usable density by 10 to 20 percent |
| ordinary mode at the second harmonic | \(n_c= \frac{4\,\varepsilon_0\,{B}^{2}}{\,m_e}\) | constraint | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227) | 1 % | 2.4e20 m^-3 at 2.5 T | inputs: electron temperature must exceed about 3 keV for absorption |
| absorption of the X2 mode, the O1 mode has half of it | \(\tau_{ec}= \frac{3.71\cdot10^{-19}\,n\,T_e\,R}{\,B}\) | causal | derived, [Wesson 2004](https://openlibrary.org/isbn/0198509227), [Dnestrovskij 2023](https://doi.org/10.1134/S0021364023602282), [Dnestrovskij 2023](https://doi.org/10.1134/S0021364023602282) against | 20 % | one pass across the field through the resonance, field as 1/R, density far below the cut-off, below 20 keV | nothing: linear absorption is well tested. theory: quasilinear flattening at high power density. **Disagreement:** T-10 and TJ-II infer 0.25 to 0.83 of the calculated absorbed power from the transport below 1.2e19 B[T] m^-3 |
| absorption of the O2 mode | \(\tau_{ec}= \frac{7.26\cdot10^{-22}\,n\,{T_e}^{2}\,R}{\,B}\) | causal | derived, common knowledge | factor 2 | one pass across the field through the resonance, field as 1/R, density far below the cut-off. An angle to the normal raises it | inputs: electron temperature |
| uniform ring (tokamak) | \(R_p= \frac{2\,\eta\,R}{\,{a}^{2}\,\kappa}\) | causal | derived, common knowledge | 20 % | uniform resistivity. A peaked temperature lowers the resistance | inputs: temperature and effective charge profiles |
| design guideline with trapped electrons (tokamak) | \(R_p= \frac{1.66\cdot10^{-7}\,Z_{eff}\,R}{\,\kappa\,{a}^{2}\,{T_e}^{1.5}}\) | causal | empirical, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | 20 % | \(A\) \(2.5\) to \(4\), parabolic profiles. Factor 4.3 - 0.6 A for trapped electrons taken at A = 3.1 | inputs: density weighted temperature, effective charge. **Disagreement:** EU-DEMO studies multiply it by 0.66 to match a transport code |
| bootstrap plus driven current (tokamak) | \(I_{ni}= I_{bs}+I_{CD}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| rest of the plasma current (tokamak) | \(I_{ind}= I_p-I_{ni}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| share without transformer (tokamak) | \(f_{ni}= \frac{\,I_{ni}}{\,I_p}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| Ohm law of the ring in the flat top (tokamak) | \(V_{loop}= \,R_p\,I_{ind}\) | causal | derived, common knowledge | 1 % | relaxed current profile | nothing: Ohm law. inputs: resistance and bootstrap current |
| power from the transformer (tokamak) | \(P_\Omega= \,V_{loop}\,I_p\) | constraint | derived, common knowledge | exact | steady magnetic energy | nothing: energy balance of the ring |
| circular ring (tokamak) | `mu0 R (ln(8 A) - 2 + l_i/2)` | constraint | derived, common knowledge | 20 % | circular section, local power law at A = 3.1 and l_i = 0.85. Elongation lowers it by 10 to 20 percent | nothing: equilibrium codes give it exactly |
| flux for the magnetic energy (tokamak) | \(\Psi_{ind}= \,L_p\,I_p\) | definition | definition | exact |  | nothing: exact at the stated definition |
| Ejima scaling of the current rise (tokamak) | \(\Psi_{res}= 0.4\,\mu_0\,R\,I_p\) | correlation | empirical, [Ejima 1982](https://doi.org/10.1088/0029-5515/22/10/006) | 20 % | \(R\) \(1.4\) to \(1.5\), \(I_p\) \(0.3\) to \(2\), coefficient 0.4 to 0.5 in ohmic plasmas, lower with early heating | experiment: depends on heating and speed of the rise. **Disagreement:** EU-DEMO studies assume 0.2 |
| flux left after the rise (tokamak) | \(\Psi_b= \Psi-\Psi_{ind}-\Psi_{res}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| duration of the inductive flat top (tokamak) | \(t_{ft}= \frac{\,\Psi_b}{\,V_{loop}}\) | causal | derived, common knowledge | 1 % | flux limit only, not heat or neutrons | inputs: difference of large fluxes over a small voltage |
| Ampere law around the axis (tokamak) | \(NI= \frac{6.283\,R\,B}{\,\mu_0}\) | constraint | derived, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | exact | vacuum field | nothing: exact without plasma |
| Ampere law, winding axis (stellarator) | \(NI= \frac{6.723\,R\,B}{\,\mu_0}\) | constraint | derived, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 5 % | 1.07 for the axis excursion and the mean over the axis in three Helias designs | nothing: exact for the integral along the axis |
| decay with 1/R from the inner leg (tokamak) | `B R/(R - a - Delta_i)` | causal | derived, common knowledge | 5 % | local power law at ITER size, 11.8 T for 5.3 T on axis | nothing: field calculation. Discrete coils add 5 to 10 percent |
| modular coils of reactor designs (stellarator) | \(B_{max}= 2.47\,B\) | correlation | simulated, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 20 % | \(B\) \(4.9\) to \(9\), seven designs with W7-X, Helias and quasi-isodynamic coils, ratio 2.05 to 2.73 | inputs: coil shape and winding pack size |
| energy density of the field | \(B_{max}^2/2\mu_0= \frac{0.5\,{B_{max}}^{2}}{\,\mu_0}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| stress of existing and designed coils | \(\sigma_c= 7.5\,B_{max}^2/2\mu_0\) | correlation | empirical, [Hartwig 2024](https://doi.org/10.1109/tasc.2023.3332613), [Warmer 2017](https://doi.org/10.1016/j.fusengdes.2017.05.034) | factor 2 | \(B_{max}\) \(13\) to \(20\), two points: 1 GPa at 20 T for a test coil and 650 MPa for a Helias plant with 13.5 T at the conductor assumed | inputs: share of steel and shape of the support. theory: finite elements for each design |
| field energy in units of the plasma volume (tokamak) | \(W_m= \frac{2.5\,{B}^{2}\,V}{\,\mu_0}\) | correlation | simulated, [Coleman 2025](https://doi.org/10.1088/1741-4326/ada6d9) | 20 % | \(B\) \(4.1\) to \(4.6\), three EU-DEMO design points, 5.0 times B^2 V/(2 mu0) within 3 percent. More in devices with a large blanket relative to the plasma | nothing: field calculation for a given design |
| field energy in units of the plasma volume (stellarator) | \(W_m= \frac{3.26\,{B}^{2}\,V}{\,\mu_0}\) | correlation | simulated, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 20 % | \(B\) \(5.4\) to \(7.1\), three Helias designs, 5.9 to 7.2 times B^2 V/(2 mu0) | nothing: field calculation for a given design |
| virial theorem, lower bound | \(M_s= \frac{\,\rho_s\,W_m}{\,\sigma_c}\) | constraint | proven, common knowledge | factor 10 | lower bound for a structure in tension at uniform stress | theory: only a bound, real structures weigh several times more. **Disagreement:** the coils and structure of a 150 GJ Helias design weigh 12 times the bound at 650 MPa |
| field gradient on the plasma surface (stellarator) | \(d_c\propto \,L_{\nabla B}\) | correlation | simulated, [Kappel 2024](https://doi.org/10.1088/1361-6587/ad1a3e) | 20 % | more than 40 configurations at equal minor radius, squared correlation 0.94, line with an intercept | theory: scaling only, slope depends on the allowed coil complexity and field error |
| decay of a field harmonic from coil to plasma | `(a/(a + d))^(m-1)` | causal | derived, common knowledge | 20 % | local power law for m = 6, a = 1.8 m, d = 1.3 m. The exponents grow with m - 1 | theory: cylinder, bent coils mix the harmonics |
| stellarator with fixed fusion power and gain (stellarator) | \(R= \frac{208}{\,{B}^{1.377}}\) | constraint | derived, [source](https://doi.org/10.48550/arxiv.2109.15189), [Lion 2025](https://doi.org/10.1016/j.fusengdes.2025.114868) | factor 2 | \(B\) \(5\) to \(9\), reactors only: about 3 GW, aspect ratio 9 to 10, ISS04 with fixed shape and temperature. Coefficient is the mean of 18 m at 5 T and 12.7 m at 9 T, each 26 percent off | theory: confinement scaling far outside its data |
| neutron power over plasma surface (tokamak) | \(q_n= \frac{0.85\,P_n}{\,S}\) | causal | derived, common knowledge | 5 % | factor 0.85 for a wall 10 to 15 percent larger than the plasma | nothing: geometry of the wall |
| neutron power over plasma surface (stellarator) | \(q_n= \frac{0.69\,P_n}{\,S}\) | causal | simulated, [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 5 % | surface 4 pi^2 R a. Ratio 0.67 to 0.74 in three Helias designs | nothing: geometry of the wall |
| peaking of the wall load (stellarator) | \(\hat q_n= 1.56\,q_n\) | correlation | simulated, [Lion 2022](https://doi.org/10.1088/1741-4326/ac6a67), [Lion 2021](https://doi.org/10.1088/1741-4326/ac2dbf) | 20 % | three Helias designs, 1.53 to 1.59 | nothing: transport calculation for a given wall |
| peaking of the wall load (tokamak) | \(\hat q_n= 1.4\,q_n\) | correlation | simulated, common knowledge, [Lion 2022](https://doi.org/10.1088/1741-4326/ac6a67) | 20 % | conformal walls, neutrons that have not collided | nothing: transport calculation for a given wall |
| damage of steel by neutrons | \(\dot d= 8\,q_n\) | causal | simulated, [Fischer 2016](https://doi.org/10.1016/j.fusengdes.2015.11.051), [Lion 2025](https://doi.org/10.1016/j.fusengdes.2025.114868) | 20 % | per year of full power at the first wall, usual damage model without recombination in the cascade | experiment: no source of 14 MeV neutrons at high fluence |
| one triton per reaction | \(\dot m_T= \frac{2.994\,P_{fus}\,m_p}{\,E_{fus}}\) | constraint | derived, common knowledge | exact | 56 kg per GW and year of full power | nothing: counting |
| reactions against losses in the core | \(f_b= 0.5\,n\,\langle\sigma v\rangle\,\tau_T^*\,\eta_f\) | causal | derived, [Abdou 2020](https://doi.org/10.1088/1741-4326/abbf35) against | factor 2 | burn-up small against one, equal mixture | theory: edge fuelling and recycling. experiment: no burning plasma. **Disagreement:** edge modelling of ITER gives 0.36 percent with a mixed gas feed and 1.8 to 3.6 percent with tritium in pellets only |
| tritium in the fuel cycle at the start | \(m_{T,0}= \frac{7.33\cdot10^{-5}\,P_{fus}}{\,f_b}\) | causal | simulated, [Abdou 2020](https://doi.org/10.1088/1741-4326/abbf35) | factor 2 | 4 h processing time, one day of reserve in a quarter of the system. Burn-up times fuelling efficiency 2 percent gives 11 kg at 3 GW | inputs: processing time and reserve. experiment: no plant |
| detailed blanket designs | \(TBR= 1.1\) | correlation | simulated, [Abdou 2020](https://doi.org/10.1088/1741-4326/abbf35), common knowledge | 5 % | upper limit 1.15 in detailed designs | experiment: no blanket has been operated. inputs: openings, steel share, nuclear data. **Disagreement:** a stellarator concept quotes an optimistic 1.3 |
| heat of blanket, wall and divertor | \(P_{th}= 1.2\,P_n+P_\alpha+P_{aux}\) | constraint | derived, common knowledge | 5 % | divertor heat used, pump heat neglected | inputs: energy multiplication of the blanket 1.2 to 1.27 |
| power cycle | \(P_{gr}= \,P_{th}\,\eta_{th}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| power supply of the heating | \(P_{he}= \frac{\,P_{aux}}{\,\eta_{wp}}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| pumps, cryogenics, buildings | \(P_{bop}= 0.06\,P_{th}\) | correlation | assumed, [Kovari 2016](https://doi.org/10.1016/j.fusengdes.2016.01.007) | factor 2 |  | inputs: coolant. Helium pumps need up to 8.5 percent of the heat, water pumps 0.05 percent |
| sum of the electric consumers | \(P_{rec}= P_{he}+P_{bop}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| generated minus used power | \(P_{net}= P_{gr}-P_{rec}\) | definition | definition | exact | during burn. A pulsed plant delivers less on average | nothing: exact at the stated definition |
| used over generated power | \(f_{rec}= \frac{\,P_{rec}}{\,P_{gr}}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| beta on axis from the mean | \(\beta_0= \,p_0/\langle p\rangle\,\beta\) | definition | definition | 5 % | same magnetic field in both, thermal part of beta | nothing: exact at the stated definition |
| classical slowing down without modes | \(-r\beta_\alpha'= 0.862\,p_\alpha/p\,\beta_0\) | causal | derived, [Bonofiglo 2026](https://doi.org/10.1017/s002237782610258x) | factor 2 | flat density, parabolic temperature, p_alpha/p on axis. beta_alpha follows T^3.5, the steepest point lies at r/a = 0.53 | inputs: temperature and density profiles |
| ion Landau and trapped electron damping (tokamak) | `0.156 T^(-1/2) x^(-3)/(1-0.051 T x^2) (sigma x^5 exp(-x^2)/(2^1.5 (1+sigma/4)) + C), x = v_A/(3 v_i), C trapped electron damping` | causal | derived, [Bonofiglo 2026](https://doi.org/10.1017/s002237782610258x), [Gorelenkov 2014](https://doi.org/10.1088/0029-5515/54/12/125001), [Collins 2017](https://doi.org/10.1088/1741-4326/aa720c) | factor 2 | \(\beta_0\) \(0.03\) to \(0.08\), deuterium and tritium, 90 percent fuel, 15 to 20 keV, Z_eff 1.6, normal shear, q near 1.3. The fit is within 10 percent of the formula, which hardly depends on T in this range | theory: radiative and continuum damping left out. inputs: q profile. **Disagreement:** TFTR: threshold in alpha beta differs by a factor of 15 with the q profile, which the formula contains only weakly |
| classical over critical gradient (tokamak) | \(R_c= \frac{\,-r\beta_\alpha'}{\,(-r\beta_\alpha')_c}\) | definition | definition, [Bass 2020](https://doi.org/10.1088/1741-4326/ab54fb) | exact | above 1 the profile relaxes towards the critical gradient. With beams the ratios of beam ions and alpha particles add up | nothing: exact at the stated definition |
| ITER base case, alpha particles alone (tokamak) | \(f_{red}= 0.141\) | correlation | simulated, [Bass 2020](https://doi.org/10.1088/1741-4326/ab54fb) | factor 2 | critical gradient transport, 15 MA. Nearly all alpha particles still slow down inside 0.8 of the radius, the loss at the edge is small | experiment: no burning plasma. theory: width of the unstable region depends on the q profile |
| ITER base case with beams of 1 MeV (tokamak) | \(f_{red}= 0.235\) | correlation | simulated, [Bass 2020](https://doi.org/10.1088/1741-4326/ab54fb) | factor 2 | as without beams. 37 percent of the beam ions move as well | experiment: no burning plasma. theory: width of the unstable region depends on the q profile |
| saturation by trapping of fast ions in the wave | \(\delta B_r/B= 0.57\,{\gamma_f/\omega}^{2}\) | causal | simulated, [Chen 2026](https://doi.org/10.48550/arXiv.2604.15024), [Todo 2018](https://doi.org/10.1007/s41614-018-0022-9) | factor 10 | \(\gamma_f/\omega\) \(6.00\cdot10^{-3}\) to \(0.06\), one mode without collisions and damping, bounce frequency 3.2 times the growth rate. Upper bound at strong drive | theory: overlap of modes, zonal flows, collisions. **Disagreement:** nonlinearity of the thermal plasma holds the amplitude at 1e-4 for a drive above 0.0075 |
| level measured in present tokamaks (tokamak) | \(\delta B_r/B= 1.00\cdot10^{-4}\) | correlation | empirical, [Salewski 2025](https://doi.org/10.1088/1741-4326/adb763), [Chen 2026](https://doi.org/10.48550/arXiv.2604.15024) | factor 2 | one mode, moderate drive | experiment: internal amplitude needs the calculated mode structure |
| definition | \(E/T_e= \frac{\,E_b}{\,T_e}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| averaging over the orbit weakens drift waves | `D/chi = 0.02 + 4.5 (T_e/E) + 8 (T_e/E)^2 + 350 (T_e/E)^3` | causal | simulated, [Waltz 2015](https://doi.org/10.1088/0029-5515/55/12/123012), [Zhang 2010](https://doi.org/10.1063/1.3379471), [Gorelenkov 2014](https://doi.org/10.1088/0029-5515/54/12/125001) | factor 2 | \(E/T_e\) \(30\) to \(1000\), electrostatic, tokamak geometry at half radius, R/a = 3. The local law with curvature is within 7 percent of the formula. No stellarator calculation | experiment: no measurement with MeV ions. **Disagreement:** transport by magnetic flutter falls more slowly with energy, its size is disputed |
| alpha transport from the heat diffusivity | \(D_\alpha= \,D_\alpha/\chi\,\chi\) | definition | definition | exact |  | nothing: exact at the stated definition |
| field line in the stray field (tokamak) | \(L_0= \frac{0.25\,a}{\,B_\perp/B_\phi}\) | causal | derived, [Kim 2026](https://doi.org/10.1088/1741-4326/ae3caa) against | factor 2 | convention with a quarter of the minor radius | inputs: eddy currents in the vessel. **Disagreement:** field lines followed in the calculated field differ in length and do not order the experiments |
| Townsend avalanche in hydrogen isotopes (tokamak) | `E = 93.76 p/ln(3.83 p L), p in Pa, L in m, E in V/m` | causal | derived, [Kim 2026](https://doi.org/10.1088/1741-4326/ae3caa), [Sinha 2022](https://doi.org/10.1088/1741-4326/ac59ea) | factor 10 | \(p_0\) \(2.00\cdot10^{-4}\) to \(0.01\), exponents at p = 1e-3 Pa and L = 4000 m. The formula holds for p L above 0.71 Pa m, near its minimum the exponent of the pressure is 0 | theory: space charge lowers the field in the avalanche, turbulence sets the losses. **Disagreement:** experiments fail far above the lower limit of the pressure in this curve |
| minimum of the avalanche curve (tokamak) | \(E_{min}= \frac{66.54}{\,L_0}\) | causal | derived, [Kim 2026](https://doi.org/10.1088/1741-4326/ae3caa) | factor 10 | at the pressure p = 0.71 Pa m/L. Lower bound, no impurities and no loss except along the field | theory: losses across the field and radiation raise the field in practice |
| voltage around the torus (tokamak) | \(V_{bd}= 6.283\,R\,E_{bd}\) | definition | definition | exact |  | nothing: exact at the stated definition |
| ITER against prefill pressure (tokamak) | \(P_{bt}= 1.24\cdot10^{4}\,{p_0}^{1.54}\) | causal | simulated, [Kim 2013](https://doi.org/10.1088/0741-3335/55/12/124032), [Lloyd 1996](https://doi.org/10.1088/0741-3335/38/9/007) | factor 2 | \(p_0\) \(2.20\cdot10^{-3}\) to \(8.50\cdot10^{-3}\), ITER only, 1 percent carbon and 1 percent beryllium, vessel volume 1400 m^3. No auxiliary power needed below 0.001 Pa. Read from a figure | inputs: impurity influx from the wall, absorption of the microwaves at low temperature |
| ionisation threshold of DIII-D scaled with the area (tokamak) | \(P_{pre}= 0.173\,{R}^{2}\) | correlation | empirical, [Sinha 2022](https://doi.org/10.1088/1741-4326/ac59ea) | factor 2 | one device, second harmonic, radial injection. The exponent is an assumption of the authors. A dense plasma before the loop voltage needs twice the power | experiment: one size. theory: absorption at low temperature |
| start by microwaves in closed flux surfaces (stellarator) | \(\tau_d= 0.015\) | correlation | empirical, [Moseev 2017](https://doi.org/10.1051/epjconf/201714703002) | factor 2 | \(P_{aux}\) \(0.6\) to \(1.8\), hydrogen, second harmonic, no dependence on pressure and power in the tested range | experiment: no scaling over devices. **Disagreement:** at 3 kW in WEGA the delay rises from 18 to 60 ms with the pressure |
