---
title: Edge and operational limits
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
    greenwald_density["Greenwald density"]:::firm
    greenwald_fraction["line average density over the Greenwald density"]:::firm
    density_limit["largest line average density in L-mode"]:::fair
    density_limit_edge["largest density at the edge of the confined plasma"]:::fair
    edge_collisionality_limit["edge collisionality at the L-mode density limit"]:::fair
    edge_collisionality["ion collisionality at the edge"]:::fair
    density_limit_h["largest edge line average density in H-mode"]:::fair
    density_limit_stellarator["largest line average density of a stellarator"]:::fair
    lh_threshold_flux["threshold power over plasma surface"]:::firm
    lh_threshold_power["power needed for the transition from L-mode to H-mode"]:::fair
    lh_density_minimum["density of lowest threshold power"]:::fair
    lh_ion_power["ion heat flux at the edge at the transition"]:::sand
    separatrix_power["power crossing the separatrix"]:::firm
    lh_power_ratio["power across the separatrix over the threshold"]:::firm
    pedestal_beta_poloidal["pedestal pressure over poloidal magnetic pressure"]:::firm
    pedestal_width["pedestal width in normalised poloidal flux"]:::fair
    pedestal_pressure["total pressure at the top of the pedestal"]:::fair
    pedestal_energy["thermal energy of a plasma at the pedestal pressure"]:::firm
    elm_energy_fraction["energy lost per edge localised mode over stored energy"]:::sand
    elm_energy["energy lost per edge localised mode"]:::firm
    elm_frequency["frequency of edge localised modes"]:::fair
    elm_fluence["peak parallel energy per area of one edge localised mode at the target"]:::sand
    elm_transport_time["ion transit time from the pedestal to the target"]:::fair
    power_width["decay length of the parallel heat flux at the outer midplane"]:::fair
    turbulence_parameter["collisionality of interchange turbulence at the separatrix"]:::firm
    integral_power_width["integral heat width mapped to the midplane"]:::firm
    parallel_heat_flux["parallel heat flux upstream"]:::fair
    target_heat_flux["heat flux perpendicular to the target"]:::fair
    sol_transmitted_fraction["share of the separatrix power that reaches the target"]:::firm
    connection_length["length of the field line from the midplane to the target"]:::fair
    separatrix_temperature["electron temperature at the separatrix"]:::fair
    target_temperature["electron temperature in front of the target"]:::sand
    target_density["electron density in front of the target"]:::fair
    momentum_fraction["target total pressure over upstream total pressure"]:::sand
    sheath_speed["ion speed at the sheath entrance"]:::fair
    floating_potential["potential drop of a floating sheath over electron temperature"]:::fair
    sheath_transmission["heat flux over particle flux times electron temperature"]:::fair
    target_particle_flux["parallel ion flux to the target"]:::firm
    target_parallel_flux["parallel heat flux in front of the target"]:::fair
    impact_energy["ion energy at impact on the target"]:::fair
    far_sol_width["decay length of the density in the scrape-off layer"]:::sand
    sol_sound_speed["sound speed at the separatrix"]:::firm
    sol_gyroradius["ion gyroradius at the sound speed in the scrape-off layer"]:::firm
    blob_speed["radial speed of a filament"]:::sand
    blob_size["radius of a filament across the field"]:::sand
    separatrix_density["electron density at the separatrix"]:::fair
    detachment_parameter["detachment parameter, 1 at partial detachment"]:::fair
    divertor_impurity["concentration of the seeded impurity in the divertor"]:::sand
    impurity_enrichment["impurity concentration in the divertor over that in the core"]:::sand
    cooling_factor["radiated power per electron and impurity ion"]:::fair
    helium_concentration["helium ash density over electron density"]:::firm
    impurity_limit["largest xenon concentration that permits burn"]:::fair
    sputter_threshold["threshold energy of physical sputtering"]:::fair
    sputter_yield["atoms removed per incident ion"]:::sand
    erosion_speed["net recession of the wall"]:::firm
    net_erosion_fraction["share of the eroded atoms that leaves"]:::firm
    neutral_penetration["depth in which recycled neutrals are ionised"]:::sand
    neutral_friction["damping rate of rotation by charge exchange"]:::sand
    pellet_penetration["penetration depth of a pellet over minor radius"]:::fair
    unrecycled_fraction["1 minus the recycling coefficient"]:::firm
    particle_replacement_time["decay time of the density after the fuelling ends"]:::sand
    radiation_wall_load["peak heat load of the first wall by radiation"]:::firm
    quench_heat_factor["energy per area over the square root of the duration"]:::firm
    melting_heat_factor["heat factor that melts the wall"]:::firm
    runaway_onset_field["measured electric field at which runaway electrons appear"]:::sand
    wetted_area["divertor power over peak heat flux, all targets"]:::fair
    strike_line_width["width of the heat flux on the target"]:::sand
    elm_free_triangularity["negative triangularity beyond which no edge localised modes occur"]:::fair
    plasma_current["plasma current"]:::input
    plasma_current -->|"1"| greenwald_density
    minor_radius["minor radius"]:::input
    minor_radius -->|"-2"| greenwald_density
    density["electron density"]:::input
    density -->|"1"| greenwald_fraction
    greenwald_density -->|"-1"| greenwald_fraction
    plasma_current -->|"1"| density_limit
    minor_radius -->|"-2"| density_limit
    ion_mass["mean ion mass"]:::input
    ion_mass -->|"0.1667"| density_limit_edge
    minor_radius -->|"0.2143"| density_limit_edge
    separatrix_power -->|"0.4762"| density_limit_edge
    major_radius["major radius"]:::input
    major_radius -->|"-1.024"| density_limit_edge
    safety_factor["safety factor"]:::input
    safety_factor -->|"-1.048"| density_limit_edge
    shape_factor["(1+elongation^2)/2"]:::input
    shape_factor -->|"-0.3333"| density_limit_edge
    magnetic_field["magnetic field on axis"]:::input
    magnetic_field -->|"0.6667"| density_limit_edge
    edge_beta["edge pressure over toroidal magnetic pressure"]:::input
    edge_beta -->|"-0.4"| edge_collisionality_limit
    edge_temperature["electron temperature at the pedestal top or at 0.9 of the radius in L-mode"]:::input
    edge_temperature -->|"-2"| edge_collisionality
    density -->|"1"| edge_collisionality
    safety_factor -->|"1"| edge_collisionality
    major_radius -->|"1"| edge_collisionality
    aspect_ratio["aspect ratio"]:::input
    aspect_ratio -->|"1.5"| edge_collisionality
    heating_power["power that heats the plasma"]:::input
    heating_power -->|"0.396"| density_limit_h
    plasma_current -->|"0.265"| density_limit_h
    safety_factor -->|"-0.323"| density_limit_h
    heating_power -->|"0.565"| density_limit_stellarator
    edge_impurity_fraction["impurity density over electron density in the radiating edge"]:::input
    edge_impurity_fraction -->|"-0.4065"| density_limit_stellarator
    configuration_factor["confinement time over ISS04"]:::input
    configuration_factor -->|"0.4065"| density_limit_stellarator
    major_radius -->|"-0.5528"| density_limit_stellarator
    minor_radius -->|"-0.6992"| density_limit_stellarator
    magnetic_field -->|"0.3415"| density_limit_stellarator
    rotational_transform["rotational transform over 2 pi"]:::input
    rotational_transform -->|"0.1667"| density_limit_stellarator
    lh_threshold_power -->|"1"| lh_threshold_flux
    surface_area["plasma surface"]:::input
    surface_area -->|"-1"| lh_threshold_flux
    density -->|"0.717"| lh_threshold_power
    magnetic_field -->|"0.803"| lh_threshold_power
    surface_area -->|"0.941"| lh_threshold_power
    ion_mass -->|"-1"| lh_threshold_power
    plasma_current -->|"0.34"| lh_density_minimum
    minor_radius -->|"-1.35"| lh_density_minimum
    magnetic_field -->|"0.62"| lh_density_minimum
    major_radius -->|"0.4"| lh_density_minimum
    density -->|"1.05"| lh_ion_power
    magnetic_field -->|"0.68"| lh_ion_power
    surface_area -->|"0.93"| lh_ion_power
    alpha_heating_power["power that alpha particles deposit in the plasma"]:::input
    alpha_heating_power -->|"+"| separatrix_power
    auxiliary_power["external heating power absorbed by the plasma"]:::input
    auxiliary_power -->|"+"| separatrix_power
    ohmic_power["ohmic heating power"]:::input
    ohmic_power -->|"+"| separatrix_power
    core_radiation_power["radiated power inside the separatrix"]:::input
    core_radiation_power -->|"+"| separatrix_power
    separatrix_power -->|"1"| lh_power_ratio
    lh_threshold_power -->|"-1"| lh_power_ratio
    pedestal_pressure -->|"1"| pedestal_beta_poloidal
    poloidal_field["poloidal magnetic field"]:::input
    poloidal_field -->|"-2"| pedestal_beta_poloidal
    pedestal_beta_poloidal -->|"0.5"| pedestal_width
    poloidal_field -->|"2"| pedestal_pressure
    pedestal_pressure -->|"1"| pedestal_energy
    volume["plasma volume"]:::input
    volume -->|"1"| pedestal_energy
    edge_temperature -->|"0.03"| elm_energy_fraction
    pedestal_density["electron density at the top of the pedestal"]:::input
    pedestal_density -->|"-0.4"| elm_energy_fraction
    elongation["elongation"]:::input
    elongation -->|"-0.4"| elm_energy_fraction
    major_radius -->|"0.4"| elm_energy_fraction
    elm_energy_fraction -->|"1"| elm_energy
    stored_energy["stored energy"]:::input
    stored_energy -->|"1"| elm_energy
    elm_power_fraction["share of the separatrix power carried by edge localised modes"]:::input
    elm_power_fraction -->|"1"| elm_frequency
    separatrix_power -->|"1"| elm_frequency
    elm_energy -->|"-1"| elm_frequency
    major_radius -->|"1"| elm_fluence
    safety_factor -->|"1"| elm_fluence
    pedestal_pressure -->|"1"| elm_fluence
    major_radius -->|"1"| elm_transport_time
    safety_factor -->|"1"| elm_transport_time
    edge_temperature -->|"-0.5"| elm_transport_time
    ion_mass -->|"0.5"| elm_transport_time
    poloidal_field -->|"-1.19"| power_width
    safety_factor -->|"2"| turbulence_parameter
    major_radius -->|"1"| turbulence_parameter
    separatrix_density -->|"1"| turbulence_parameter
    separatrix_temperature -->|"-2"| turbulence_parameter
    effective_charge["effective ion charge"]:::input
    effective_charge -->|"1"| turbulence_parameter
    power_width -->|"+"| integral_power_width
    spreading_width["spreading of the heat flux in the divertor mapped to the midplane"]:::input
    spreading_width -->|"+"| integral_power_width
    separatrix_power -->|"1"| parallel_heat_flux
    outer_power_share["share of the power that flows to the outer divertor"]:::input
    outer_power_share -->|"1"| parallel_heat_flux
    magnetic_field -->|"1"| parallel_heat_flux
    poloidal_field -->|"-1"| parallel_heat_flux
    major_radius -->|"-1"| parallel_heat_flux
    power_width -->|"-1"| parallel_heat_flux
    separatrix_power -->|"1"| target_heat_flux
    outer_power_share -->|"1"| target_heat_flux
    sol_transmitted_fraction -->|"1"| target_heat_flux
    major_radius -->|"-1"| target_heat_flux
    integral_power_width -->|"-1"| target_heat_flux
    flux_expansion["width at the target over width at the midplane"]:::input
    flux_expansion -->|"-1"| target_heat_flux
    sol_radiated_fraction["share of the separatrix power radiated outside the separatrix"]:::input
    sol_radiated_fraction -->|"-1.5"| sol_transmitted_fraction
    safety_factor -->|"1"| connection_length
    major_radius -->|"1"| connection_length
    major_radius -->|"1"| connection_length
    island_transform["rotational transform of the field lines around the divertor island"]:::input
    island_transform -->|"-1"| connection_length
    parallel_heat_flux -->|"0.2857"| separatrix_temperature
    connection_length -->|"0.2857"| separatrix_temperature
    parallel_conductivity["parallel electron heat conductivity over T^(5/2)"]:::input
    parallel_conductivity -->|"-0.2857"| separatrix_temperature
    ion_mass -->|"1"| target_temperature
    parallel_heat_flux -->|"2"| target_temperature
    sol_transmitted_fraction -->|"2"| target_temperature
    sheath_transmission -->|"-2"| target_temperature
    separatrix_density -->|"-2"| target_temperature
    separatrix_temperature -->|"-2"| target_temperature
    momentum_fraction -->|"-2"| target_temperature
    separatrix_density -->|"1"| target_density
    separatrix_temperature -->|"1"| target_density
    target_temperature -->|"-1"| target_density
    momentum_fraction -->|"1"| target_density
    target_temperature -->|"0.295"| momentum_fraction
    target_temperature -->|"0.5"| sheath_speed
    ion_mass -->|"-0.5"| sheath_speed
    ion_mass -->|"0.176"| floating_potential
    floating_potential -->|"0.387"| sheath_transmission
    target_density -->|"1"| target_particle_flux
    sheath_speed -->|"1"| target_particle_flux
    parallel_heat_flux -->|"1"| target_parallel_flux
    sol_transmitted_fraction -->|"1"| target_parallel_flux
    target_temperature -->|"1"| impact_energy
    sol_diffusivity["effective particle diffusivity in the scrape-off layer"]:::input
    sol_diffusivity -->|"0.5"| far_sol_width
    connection_length -->|"0.5"| far_sol_width
    sol_sound_speed -->|"-0.5"| far_sol_width
    separatrix_temperature -->|"0.5"| sol_sound_speed
    ion_mass -->|"-0.5"| sol_sound_speed
    separatrix_temperature -->|"0.5"| sol_gyroradius
    ion_mass -->|"0.5"| sol_gyroradius
    magnetic_field -->|"-1"| sol_gyroradius
    sol_sound_speed -->|"1"| blob_speed
    blob_size -->|"0.5"| blob_speed
    major_radius -->|"-0.5"| blob_speed
    connection_length -->|"0.4"| blob_size
    sol_gyroradius -->|"0.8"| blob_size
    major_radius -->|"-0.2"| blob_size
    divertor_pressure["neutral pressure in the divertor"]:::input
    divertor_pressure -->|"0.31"| separatrix_density
    separatrix_power -->|"1"| detachment_parameter
    major_radius -->|"-1"| detachment_parameter
    divertor_pressure -->|"-1"| detachment_parameter
    integral_power_width -->|"-1"| detachment_parameter
    divertor_impurity -->|"-0.419"| detachment_parameter
    impurity_efficiency["radiation of an impurity relative to deuterium in the detachment law"]:::input
    impurity_efficiency -->|"-0.419"| detachment_parameter
    parallel_heat_flux -->|"1.59"| divertor_impurity
    separatrix_density -->|"-2.457"| divertor_impurity
    connection_length -->|"-0.883"| divertor_impurity
    impurity_charge["charge number of the impurity"]:::input
    impurity_charge -->|"-0.5"| impurity_enrichment
    divertor_pressure -->|"-0.4"| impurity_enrichment
    ionisation_ratio["first ionisation energy over that of hydrogen"]:::input
    ionisation_ratio -->|"-5.8"| impurity_enrichment
    electron_temperature["electron temperature"]:::input
    electron_temperature -->|"0"| cooling_factor
    lawson_parameter["density times energy confinement time"]:::input
    lawson_parameter -->|"1"| helium_concentration
    fusion_reactivity["reactivity of D-T in a Maxwellian plasma"]:::input
    fusion_reactivity -->|"1"| helium_concentration
    helium_time_ratio["helium residence time over energy confinement time"]:::input
    helium_time_ratio -->|"1"| helium_concentration
    fuel_fraction["deuterium and tritium density over electron density"]:::input
    fuel_fraction -->|"2"| helium_concentration
    helium_time_ratio -->|"-0.49"| impurity_limit
    surface_binding_energy["surface binding energy of the wall"]:::input
    surface_binding_energy -->|"1"| sputter_threshold
    mass_ratio_projectile["projectile mass over target mass"]:::input
    mass_ratio_projectile -->|"-0.92"| sputter_threshold
    impact_energy -->|"1.5"| sputter_yield
    sputter_yield -->|"1"| erosion_speed
    target_ion_flux["ion flux perpendicular to the target"]:::input
    target_ion_flux -->|"1"| erosion_speed
    net_erosion_fraction -->|"1"| erosion_speed
    wall_atom_density["atom density of the wall"]:::input
    wall_atom_density -->|"-1"| erosion_speed
    redeposited_fraction["share of the eroded atoms deposited nearby"]:::input
    redeposited_fraction -->|"-9"| net_erosion_fraction
    density -->|"-1"| neutral_penetration
    neutral_density["neutral density at the edge of the confined plasma"]:::input
    neutral_density -->|"1"| neutral_friction
    electron_temperature -->|"-0.5556"| pellet_penetration
    density -->|"-0.1111"| pellet_penetration
    pellet_atoms["atoms in the pellet"]:::input
    pellet_atoms -->|"0.1852"| pellet_penetration
    pellet_speed["speed of the pellet"]:::input
    pellet_speed -->|"0.3333"| pellet_penetration
    recycling_coefficient["ions returned per ion lost"]:::input
    recycling_coefficient -->|"-49"| unrecycled_fraction
    particle_confinement_time["particle confinement time"]:::input
    particle_confinement_time -->|"1"| particle_replacement_time
    unrecycled_fraction -->|"-1"| particle_replacement_time
    total_radiated_power["radiated power of core and edge"]:::input
    total_radiated_power -->|"1"| radiation_wall_load
    surface_area -->|"-1"| radiation_wall_load
    radiation_peaking["peak over mean radiation load"]:::input
    radiation_peaking -->|"1"| radiation_wall_load
    stored_energy -->|"1"| quench_heat_factor
    quench_energy_fraction["share of the thermal energy that reaches the surface"]:::input
    quench_energy_fraction -->|"1"| quench_heat_factor
    quench_wetted_area["area that receives the energy of the thermal quench"]:::input
    quench_wetted_area -->|"-1"| quench_heat_factor
    thermal_quench_time["duration of the fast loss of thermal energy"]:::input
    thermal_quench_time -->|"-0.5"| quench_heat_factor
    wall_effusivity["square root of conductivity, density and heat capacity"]:::input
    wall_effusivity -->|"1"| melting_heat_factor
    wall_temperature_rise["melting temperature minus initial temperature"]:::input
    wall_temperature_rise -->|"1"| melting_heat_factor
    runaway_critical_field["electric field below which no runaway electrons exist"]:::input
    runaway_critical_field -->|"1"| runaway_onset_field
    separatrix_power -->|"0.44"| wetted_area
    separatrix_power -->|"1"| target_heat_flux
    sol_transmitted_fraction -->|"1"| target_heat_flux
    wetted_area -->|"-1"| target_heat_flux
```

## Quantities

| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |
|---|---|---|---|---|---|---|
| Greenwald density | \(n_G\) | m^-3 | \(1.00\cdot10^{19}\) to \(1.00\cdot10^{21}\) | - | - |  |
| line average density over the Greenwald density | \(f_G\) | 1 | \(0.1\) to \(1.5\) | - | 5 % | interferometry |
| largest line average density in L-mode | \(n_{lim}\) | m^-3 | \(2.00\cdot10^{19}\) to \(1.20\cdot10^{21}\) | - | 5 % | interferometry before the disruption |
| largest edge line average density in H-mode | \(n_{lim,H}\) | m^-3 | \(3.00\cdot10^{19}\) to \(5.00\cdot10^{20}\) | - | 20 % | interferometry at the return to L-mode |
| largest density at the edge of the confined plasma | \(n_{lim,e}\) | m^-3 | \(1.00\cdot10^{19}\) to \(1.00\cdot10^{21}\) | - | 20 % | Thomson scattering before the radiative instability |
| largest line average density of a stellarator | \(n_c\) | m^-3 | - | \(2.00\cdot10^{19}\) to \(1.00\cdot10^{21}\) | 5 % | interferometry before the radiative collapse |
| (1+elongation^2)/2 | \(S_\kappa\) | 1 | \(1\) to \(3.6\) | - | 5 % | equilibrium reconstruction |
| power crossing the separatrix | \(P_{sep}\) | MW | \(0.1\) to \(200\) | \(0.1\) to \(300\) | 20 % | heating minus bolometry |
| electron temperature at the pedestal top or at 0.9 of the radius in L-mode | \(T_{edge}\) | keV | \(0.05\) to \(5\) | \(0.05\) to \(3\) | 5 % | Thomson scattering |
| ion collisionality at the edge | \(\nu_{*,edge}\) | 1 | \(0.05\) to \(500\) | - | 20 % | Thomson scattering |
| edge collisionality at the L-mode density limit | \(\nu_{*,lim}\) | 1 | \(10\) to \(500\) | - | 20 % | Thomson scattering |
| edge pressure over toroidal magnetic pressure | \(\beta_{T,edge}\) | 1 | \(1.00\cdot10^{-5}\) to \(0.01\) | - | 20 % | Thomson scattering |
| impurity density over electron density in the radiating edge | \(f_{imp}\) | 1 | \(1.00\cdot10^{-3}\) to \(0.05\) | \(1.00\cdot10^{-3}\) to \(0.1\) | factor 2 | effective charge |
| power needed for the transition from L-mode to H-mode | \(P_{LH}\) | MW | \(0.3\) to \(200\) | - | 20 % | power ramp |
| threshold power over plasma surface | \(P_{LH}/S\) | MW m^-2 | \(0.01\) to \(0.6\) | - | 20 % | power ramp |
| factor of the divertor configuration in the threshold | \(D\) | 1 | \(1\) to \(2\) | - | 20 % | threshold in two divertor configurations |
| density of lowest threshold power | \(n_{min}\) | m^-3 | \(1.50\cdot10^{19}\) to \(2.00\cdot10^{20}\) | - | 20 % | power ramps at several densities |
| ion heat flux at the edge at the transition | \(Q_{i,LH}\) | MW | \(0.1\) to \(100\) | - | factor 2 | power balance |
| power across the separatrix over the threshold | \(f_{LH}\) | 1 | \(0.5\) to \(5\) | - | 20 % | bolometry and scaling |
| total pressure at the top of the pedestal | \(p_{ped}\) | Pa | \(1000\) to \(4.00\cdot10^{5}\) | - | 5 % | Thomson scattering, charge exchange |
| electron density at the top of the pedestal | \(n_{ped}\) | m^-3 | \(1.00\cdot10^{19}\) to \(5.00\cdot10^{20}\) | - | 5 % | Thomson scattering |
| pedestal pressure over poloidal magnetic pressure | \(\beta_{p,ped}\) | 1 | \(0.05\) to \(1\) | - | 20 % | profiles and reconstruction |
| pedestal width in normalised poloidal flux | \(\Delta_\psi\) | 1 | \(0.02\) to \(0.1\) | - | 20 % | fit to Thomson scattering |
| thermal energy of a plasma at the pedestal pressure | \(W_{ped}\) | MJ | \(0.01\) to \(150\) | - | 20 % | profiles |
| energy lost per edge localised mode over stored energy | \(\Delta W/W\) | 1 | \(3.00\cdot10^{-3}\) to \(0.15\) | - | 20 % | fast equilibrium reconstruction |
| energy lost per edge localised mode | \(\Delta W_{ELM}\) | MJ | \(1.00\cdot10^{-3}\) to \(50\) | - | 20 % | fast equilibrium reconstruction |
| frequency of edge localised modes | \(f_{ELM}\) | Hz | \(1\) to \(1000\) | - | 1 % | divertor light |
| share of the separatrix power carried by edge localised modes | \(\alpha_{ELM}\) | 1 | \(0.1\) to \(0.5\) | - | 20 % | infrared thermography |
| peak parallel energy per area of one edge localised mode at the target | \(\varepsilon_\parallel\) | MJ m^-2 | \(0.1\) to \(50\) | - | 20 % | infrared thermography |
| ion transit time from the pedestal to the target | \(\tau_\parallel\) | s | \(1.00\cdot10^{-4}\) to \(3.00\cdot10^{-4}\) | - | 20 % | infrared thermography |
| electron density at the separatrix | \(n_{sep}\) | m^-3 | \(5.00\cdot10^{18}\) to \(3.00\cdot10^{20}\) | \(1.00\cdot10^{18}\) to \(1.00\cdot10^{20}\) | 20 % | Thomson scattering |
| electron temperature at the separatrix | \(T_{sep}\) | eV | \(40\) to \(400\) | \(20\) to \(200\) | 20 % | Thomson scattering, two-point model |
| collisionality of interchange turbulence at the separatrix | \(\alpha_t\) | 1 | \(0.05\) to \(1.4\) | - | 20 % | Thomson scattering |
| decay length of the parallel heat flux at the outer midplane | \(\lambda_q\) | mm | \(0.3\) to \(8\) | \(5\) to \(20\) | 20 % | infrared thermography of the target, probes |
| integral heat width mapped to the midplane | \(\lambda_{int}\) | mm | \(0.6\) to \(15\) | - | 20 % | infrared thermography |
| spreading of the heat flux in the divertor mapped to the midplane | \(S\) | mm | \(0.2\) to \(4\) | - | 20 % | infrared thermography |
| share of the power that flows to the outer divertor | \(f_{out}\) | 1 | \(0.4\) to \(0.8\) | - | 20 % | infrared thermography |
| width at the target over width at the midplane | \(f_x\) | 1 | \(2\) to \(20\) | - | 5 % | reconstruction |
| parallel heat flux upstream | \(q_\parallel\) | MW m^-2 | \(50\) to \(1.00\cdot10^{4}\) | \(10\) to \(500\) | factor 2 | thermography mapped along the field |
| parallel heat flux in front of the target | \(q_{\parallel t}\) | MW m^-2 | \(1\) to \(3000\) | \(1\) to \(400\) | 20 % | thermography mapped along the field |
| heat flux perpendicular to the target | \(q_t\) | MW m^-2 | \(0.1\) to \(50\) | \(0.1\) to \(10\) | 20 % | infrared thermography |
| share of the separatrix power radiated outside the separatrix | \(f_{rad}\) | 1 | \(0.1\) to \(0.97\) | \(0.1\) to \(0.97\) | 20 % | bolometry |
| share of the separatrix power that reaches the target | \(1-f_{rad}\) | 1 | \(0.03\) to \(0.9\) | \(0.03\) to \(0.9\) | 20 % | bolometry |
| length of the field line from the midplane to the target | \(L_\parallel\) | m | \(8\) to \(170\) | \(50\) to \(500\) | 5 % | field line tracing |
| rotational transform of the field lines around the divertor island | \(\iota_i\) | 1 | - | \(0.03\) to \(0.3\) | 20 % | field line tracing |
| electron temperature in front of the target | \(T_t\) | eV | \(0.5\) to \(60\) | \(1\) to \(60\) | 20 % | Langmuir probes |
| electron density in front of the target | \(n_t\) | m^-3 | \(1.00\cdot10^{19}\) to \(3.00\cdot10^{21}\) | \(1.00\cdot10^{18}\) to \(1.00\cdot10^{20}\) | factor 2 | Langmuir probes, Stark broadening |
| parallel ion flux to the target | \(\Gamma_t\) | m^-2 s^-1 | \(1.00\cdot10^{23}\) to \(5.00\cdot10^{25}\) | \(1.00\cdot10^{22}\) to \(1.00\cdot10^{24}\) | 20 % | Langmuir probes |
| target total pressure over upstream total pressure | \(1-f_{mom}\) | 1 | \(0.02\) to \(1\) | \(0.1\) to \(1\) | factor 2 | Langmuir probes and Thomson scattering |
| heat flux over particle flux times electron temperature | \(\gamma\) | 1 | \(5\) to \(9\) | \(5\) to \(9\) | 20 % | probes and thermography |
| ion speed at the sheath entrance | \(c_t\) | m s^-1 | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{5}\) | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{5}\) | 20 % | Mach probes |
| potential drop of a floating sheath over electron temperature | \(|e\phi_f|/T_e\) | 1 | \(2.4\) to \(3.5\) | \(2.4\) to \(3.5\) | 20 % | Langmuir probes |
| decay length of the density in the scrape-off layer | \(\lambda_n\) | mm | \(5\) to \(100\) | \(10\) to \(100\) | 20 % | probes, lithium beam |
| effective particle diffusivity in the scrape-off layer | \(D_{SOL}\) | m^2 s^-1 | \(0.1\) to \(3\) | \(0.1\) to \(3\) | factor 10 | inferred from the decay length |
| effective cross-field heat diffusivity in the scrape-off layer | \(\chi_{SOL}\) | m^2 s^-1 | \(0.1\) to \(3\) | \(0.5\) to \(5\) | factor 10 | fit of a transport code |
| sound speed at the separatrix | \(c_{s}\) | m s^-1 | \(4.00\cdot10^{4}\) to \(2.00\cdot10^{5}\) | \(3.00\cdot10^{4}\) to \(1.50\cdot10^{5}\) | 20 % | from the temperature |
| ion gyroradius at the sound speed in the scrape-off layer | \(\rho_s\) | m | \(1.00\cdot10^{-4}\) to \(2.00\cdot10^{-3}\) | \(1.00\cdot10^{-4}\) to \(2.00\cdot10^{-3}\) | - |  |
| radius of a filament across the field | \(\delta_b\) | m | \(3.00\cdot10^{-3}\) to \(0.05\) | \(3.00\cdot10^{-3}\) to \(0.03\) | 20 % | probes, gas puff imaging |
| radial speed of a filament | \(v_b\) | m s^-1 | \(50\) to \(3000\) | \(10\) to \(500\) | 20 % | gas puff imaging, probes |
| parallel electron heat conductivity over T^(5/2) | \(\kappa_0\) | W m^-1 eV^-3.5 | \(1500\) to \(3000\) | \(1500\) to \(3000\) | - |  |
| neutral pressure in the divertor | \(p_0\) | Pa | \(0.1\) to \(20\) | \(0.01\) to \(0.5\) | 5 % | pressure gauges |
| concentration of the seeded impurity in the divertor | \(c_{Z,div}\) | 1 | \(1.00\cdot10^{-3}\) to \(0.2\) | \(1.00\cdot10^{-3}\) to \(0.1\) | factor 2 | spectroscopy |
| radiation of an impurity relative to deuterium in the detachment law | \(f_Z\) | 1 | \(18\) to \(90\) | - | - |  |
| detachment parameter, 1 at partial detachment | \(q_{det}\) | 1 | \(0.2\) to \(10\) | - | 20 % | thermography and shunt currents |
| integral of L_Z T^(1/2) dT along the scrape-off layer | \(L_{INT}\) | W m^3 eV^1.5 | \(1.00\cdot10^{-30}\) to \(3.00\cdot10^{-29}\) | - | - |  |
| impurity concentration in the divertor over that in the core | \(\eta_Z\) | 1 | \(0.2\) to \(20\) | - | factor 2 | spectroscopy, penning gauge |
| first ionisation energy over that of hydrogen | \(E_{iz,Z}/E_{iz,H}\) | 1 | \(0.9\) to \(1.8\) | - | - |  |
| helium ash density over electron density | \(c_{He}\) | 1 | \(0\) to \(0.15\) | \(0\) to \(0.15\) | 20 % | charge exchange spectroscopy |
| helium residence time over energy confinement time | \(\rho_*^{He}\) | 1 | \(3\) to \(10\) | \(3\) to \(10\) | 20 % | decay after a helium puff |
| volume pumped per second | \(S_p\) | m^3 s^-1 | \(1\) to \(150\) | \(1\) to \(150\) | 5 % | gas calibration |
| largest xenon concentration that permits burn | \(c_{Xe,max}\) | 1 | \(1.00\cdot10^{-5}\) to \(1.00\cdot10^{-3}\) | \(1.00\cdot10^{-5}\) to \(1.00\cdot10^{-3}\) | - |  |
| ion energy at impact on the target | \(E_i\) | eV | \(2\) to \(300\) | \(5\) to \(300\) | factor 2 | from the temperature |
| threshold energy of physical sputtering | \(E_{th}\) | eV | \(5\) to \(500\) | \(5\) to \(500\) | 20 % | ion beams |
| projectile mass over target mass | \(M_1/M_2\) | 1 | \(5.00\cdot10^{-3}\) to \(0.2\) | \(5.00\cdot10^{-3}\) to \(0.2\) | - |  |
| surface binding energy of the wall | \(E_s\) | eV | \(3\) to \(9\) | \(3\) to \(9\) | - |  |
| atoms removed per incident ion | \(Y\) | 1 | \(1.00\cdot10^{-5}\) to \(0.3\) | \(1.00\cdot10^{-5}\) to \(0.3\) | factor 2 | weight loss, spectroscopy |
| share of the eroded atoms deposited nearby | \(f_{re}\) | 1 | \(0.3\) to \(0.99\) | \(0.3\) to \(0.99\) | factor 2 | marker samples |
| share of the eroded atoms that leaves | \(1-f_{re}\) | 1 | \(0.01\) to \(0.7\) | \(0.01\) to \(0.7\) | factor 2 | marker samples |
| atom density of the wall | \(n_W\) | m^-3 | \(6.00\cdot10^{28}\) to \(1.30\cdot10^{29}\) | \(6.00\cdot10^{28}\) to \(1.30\cdot10^{29}\) | - |  |
| ion flux perpendicular to the target | \(\Gamma_\perp\) | m^-2 s^-1 | \(1.00\cdot10^{21}\) to \(6.00\cdot10^{25}\) | \(1.00\cdot10^{21}\) to \(1.00\cdot10^{24}\) | 20 % | Langmuir probes |
| net recession of the wall | \(v_{er}\) | m s^-1 | \(1.00\cdot10^{-14}\) to \(1.00\cdot10^{-6}\) | \(1.00\cdot10^{-14}\) to \(1.00\cdot10^{-8}\) | factor 2 | marker samples |
| depth in which recycled neutrals are ionised | \(\lambda_0\) | m | \(1.00\cdot10^{-3}\) to \(0.2\) | \(3.00\cdot10^{-3}\) to \(0.3\) | factor 2 | Balmer light |
| neutral density at the edge of the confined plasma | \(n_0\) | m^-3 | \(1.00\cdot10^{14}\) to \(1.00\cdot10^{17}\) | \(1.00\cdot10^{14}\) to \(1.00\cdot10^{17}\) | factor 10 | Balmer light with an atomic model |
| damping rate of rotation by charge exchange | \(\nu_{cx}\) | s^-1 | \(3\) to \(3000\) | \(3\) to \(3000\) | factor 10 | from the neutral density |
| ions returned per ion lost | \(R_c\) | 1 | \(0.9\) to \(0.999\) | \(0.9\) to \(0.999\) | factor 2 | decay of the density |
| 1 minus the recycling coefficient | \(1-R_c\) | 1 | \(1.00\cdot10^{-3}\) to \(0.1\) | \(1.00\cdot10^{-3}\) to \(0.1\) | factor 2 | decay of the density |
| particle confinement time | \(\tau_p\) | s | \(0.01\) to \(20\) | \(0.01\) to \(20\) | factor 2 | particle balance |
| decay time of the density after the fuelling ends | \(\tau_p^*\) | s | \(0.1\) to \(1000\) | \(0.1\) to \(1000\) | 20 % | decay of the density |
| peak heat load of the first wall by radiation | \(q_{w}\) | MW m^-2 | \(0.01\) to \(1\) | \(0.01\) to \(1\) | 20 % | bolometry |
| peak over mean radiation load | \(f_{pk}\) | 1 | \(1\) to \(3\) | \(1\) to \(4\) | 20 % | bolometry |
| radiated power of core and edge | \(P_{rad}\) | MW | \(0.1\) to \(500\) | \(0.1\) to \(500\) | 20 % | bolometry |
| share of the thermal energy that reaches the surface | \(f_{TQ}\) | 1 | \(0.1\) to \(1\) | - | factor 2 | bolometry and thermography |
| area that receives the energy of the thermal quench | \(A_{TQ}\) | m^2 | \(1\) to \(700\) | - | factor 2 | thermography |
| energy per area over the square root of the duration | \(F_{TQ}\) | MJ m^-2 s^-0.5 | \(1\) to \(1000\) | - | factor 2 | thermography |
| heat factor that melts the wall | \(F_{melt}\) | MJ m^-2 s^-0.5 | \(15\) to \(60\) | \(15\) to \(60\) | 20 % | plasma gun, electron beam |
| square root of conductivity, density and heat capacity | \(e_w\) | W m^-2 K^-1 s^0.5 | \(5000\) to \(4.00\cdot10^{4}\) | \(5000\) to \(4.00\cdot10^{4}\) | 5 % | laboratory |
| melting temperature minus initial temperature | \(\Delta T_m\) | K | \(1000\) to \(3400\) | \(1000\) to \(3400\) | 5 % | thermography |
| penetration depth of a pellet over minor radius | \(\lambda_p/a\) | 1 | \(0.05\) to \(1\) | \(0.05\) to \(1\) | 5 % | light of the pellet cloud |
| atoms in the pellet | \(N_p\) | 1 | \(1.00\cdot10^{19}\) to \(1.00\cdot10^{22}\) | \(1.00\cdot10^{19}\) to \(1.00\cdot10^{22}\) | 20 % | microwave cavity |
| speed of the pellet | \(v_p\) | m s^-1 | \(100\) to \(1500\) | \(100\) to \(1500\) | 1 % | time of flight |
| measured electric field at which runaway electrons appear | \(E_{on}\) | V m^-1 | \(0.02\) to \(3\) | - | factor 2 | loop voltage and hard X-rays |
| divertor power over peak heat flux, all targets | \(A_w\) | m^2 | \(0.3\) to \(5\) | \(0.3\) to \(10\) | 20 % | infrared thermography |
| width of the heat flux on the target | \(w_t\) | mm | - | \(5\) to \(100\) | 20 % | infrared thermography |
| negative triangularity beyond which no edge localised modes occur | \(-\delta_c\) | 1 | \(0.05\) to \(0.4\) | - | 20 % | equilibrium reconstruction |

## Relations

| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |
|---|---|---|---|---|---|---|
| definition (tokamak) | \(n_G= \frac{3.18\cdot10^{19}\,I_p}{\,{a}^{2}}\) | definition | definition | exact |  | nothing: definition |
| definition (tokamak) | \(f_G= \frac{\,n}{\,n_G}\) | definition | definition | exact |  | nothing: definition |
| Greenwald limit of L-mode (tokamak) | \(n_{lim}= \frac{3.18\cdot10^{19}\,I_p}{\,{a}^{2}}\) | correlation | empirical, [Maris 2025](https://doi.org/10.1088/1741-4326/ad90f0), [Hurst 2024](https://doi.org/10.1103/PhysRevLett.133.055101) against, [Liu 2025](https://doi.org/10.48550/arXiv.2505.02710) against, [Ding 2024](https://doi.org/10.1038/s41586-024-07313-3) against, [Giacomin 2022](https://doi.org/10.1103/physrevlett.128.185003) | 20 % | \(a\) \(0.2\) to \(1\), flat density profiles, gas fuelling, Ohmic or weakly heated L-mode | theory: no power, temperature or impurity in the law. A soft limit of the edge density. **Disagreement:** 1.3 to 1.65 on EAST, 1.3 in DIII-D H-mode, up to 10 in MST |
| limit by resistive interchange turbulence (tokamak) | \(n_{lim,e}= \frac{2.62\cdot10^{20}\,{M}^{0.1667}\,{a}^{0.2143}\,{P_{sep}}^{0.4762}\,{B}^{0.6667}}{\,{R}^{1.024}\,{q}^{1.048}\,{S_\kappa}^{0.3333}}\) | causal | derived, [Giacomin 2022](https://doi.org/10.1103/physrevlett.128.185003), [Giacomin 2022](https://doi.org/10.1103/physrevlett.128.185003) | 20 % | \(P_{sep}\) \(0.1\) to \(9\), \(R\) \(0.9\) to \(3\), pressure length equals the minor radius, conducted heat in the scrape-off layer. One fitted factor 3.3 +- 0.3 | experiment: separatrix power known to 50 percent. inputs: no impurity or neutral in the law. **Disagreement:** Bernert and Huber find weaker or no power dependence in H-mode on JET |
| the same law with the plasma current (tokamak) | \(n_{lim,e}= \frac{4.85\cdot10^{19}\,{M}^{0.1667}\,{P_{sep}}^{0.4762}\,{R}^{0.0238}\,{I_p}^{1.048}}{\,{B}^{0.381}\,{S_\kappa}^{1.381}\,{a}^{1.881}}\) | causal | derived, [Giacomin 2022](https://doi.org/10.1103/physrevlett.128.185003) | 20 % | safety factor q = 5 a^2 B shape_factor/(R I) | theory: q of a cylinder. **Disagreement:** equation 13 of the source prints a proportionality with the shape exponent -1/3, which assumes q without elongation |
| limit by power balance and radiation (tokamak) | \(n_{lim}\propto \frac{\,{I_p}^{0.4444}\,{P}^{0.4444}}{\,{a}^{1.778}}\) | causal | derived, [Zanca 2019](https://doi.org/10.1088/1741-4326/ab3b31) | 20 % | heated L-mode, radiation of light impurities and neutrals | inputs: effective charge and neutral density in the prefactor. **Disagreement:** turbulence instead of radiation as the cause in the model of Giacomin |
| boundary of the radiative state before the disruption (tokamak) | \(\nu_{*,lim}= \frac{3.5}{\,{\beta_{T,edge}}^{0.4}}\) | correlation | empirical, [Maris 2025](https://doi.org/10.1088/1741-4326/ad90f0) | 20 % | \(\beta_{T,edge}\) \(1.00\cdot10^{-5}\) to \(1.00\cdot10^{-3}\), L-mode, deuterium, no large impurity injection, temperature and density at the edge of the confined plasma | theory: a separating line, not a mechanism. inputs: impurities not in the set |
| the same boundary in engineering quantities (tokamak) | \(n_{lim,e}= \frac{1.40\cdot10^{20}\,{I_p}^{0.79}\,T_{edge}}{\,{a}^{1.3}}\) | correlation | empirical, [Maris 2025](https://doi.org/10.1088/1741-4326/ad90f0) | 20 % | as for the boundary in collisionality. Units of the coefficient 1e20 m^-3, MA, m, keV, the last inferred from the plotted range | inputs: the edge temperature has to be known |
| definition with q R over the thermal speed and the trapped fraction (tokamak) | \(\nu_{*,edge}= \frac{4.90\cdot10^{-24}\,n\,q\,R\,{A}^{1.5}}{\,{T_{edge}}^{2}}\) | definition | definition | 20 % | coefficient for a Coulomb logarithm of 17, deuterium, equation 2 of the density limit study | theory: numerical factor convention. **Disagreement:** the numerical factor differs by about 2 between conventions |
| H-mode limit of ASDEX Upgrade (tokamak) | \(n_{lim,H}= \frac{5.06\cdot10^{19}\,{P}^{0.396}\,{I_p}^{0.265}}{\,{q}^{0.323}}\) | correlation | empirical, [Bernert 2015](https://doi.org/10.1088/0741-3335/57/1/014038), [Huber 2017](https://doi.org/10.1088/1741-4326/aa663a) against | 20 % | \(I_p\) \(0.6\) to \(1.2\), ASDEX Upgrade only, edge line average density, 95 percent intervals +-0.13 of the exponents | experiment: one device, so no size dependence. **Disagreement:** density limit of JET independent of power |
| separatrix density at the H-mode limit (tokamak) | \(n_{sep}= 0.45\,n_G\) | constraint | empirical, common knowledge | 20 % | between 0.4 and 0.5 of the Greenwald density | theory: ballooning limit in the drift width, no proof that it acts. **Disagreement:** exceeded in regimes with small modes at high triangularity |
| Sudo limit (stellarator) | \(n_c= \frac{2.50\cdot10^{19}\,{P}^{0.5}\,{B}^{0.5}}{\,a\,{R}^{0.5}}\) | correlation | empirical, [Fuchert 2020](https://doi.org/10.1088/1741-4326/ab6d40), [Alonso 2022](https://doi.org/10.48550/arXiv.2109.15189) | factor 2 | \(R\) \(1\) to \(5.5\), wall conditions of the 1980s | inputs: impurity content not in the law. **Disagreement:** exceeded in W7-X after boronisation and in detached plasmas |
| radiative collapse with ISS04 transport (stellarator) | \(n_c= \frac{6.76\cdot10^{18}\,{P}^{0.565}\,{f_{ren}}^{0.4065}\,{B}^{0.3415}\,{\iota}^{0.1667}}{\,{f_{imp}}^{0.4065}\,{R}^{0.5528}\,{a}^{0.6992}}\) | causal | derived, [Fuchert 2020](https://doi.org/10.1088/1741-4326/ab6d40), common knowledge | 20 % | \(P\) \(1\) to \(7\), light impurities radiating at the edge, coefficient from the W7-X standard configuration for oxygen | inputs: impurity fraction at the edge and its radiation are fitted. **Disagreement:** discharges above it with a detached smaller plasma |
| threshold per surface (tokamak) | \(P_{LH}/S= \frac{\,P_{LH}}{\,S}\) | definition | definition | exact |  | nothing: definition |
| ITPA scaling of 2008 (tokamak) | \(P_{LH}= 2.23\cdot10^{-16}\,{n}^{0.717}\,{B}^{0.803}\,{S}^{0.941}\) | correlation | empirical, [Martin 2008](https://doi.org/10.1088/1742-6596/123/1/012033), [Delabie 2026](https://doi.org/10.1088/1741-4326/ae39f2) against | 20 % | \(S\) \(5\) to \(200\), \(n\) \(2.00\cdot10^{19}\) to \(2.00\cdot10^{20}\), deuterium, mostly carbon walls, density above the minimum | theory: no mechanism. inputs: loss power without radiation. **Disagreement:** metal walls 25 to 30 percent lower, spherical tokamaks and CHS above it |
| ITPA scaling with the isotope mass (tokamak) | \(P_{LH}= \frac{4.46\cdot10^{-16}\,{n}^{0.717}\,{B}^{0.803}\,{S}^{0.941}}{\,M}\) | correlation | empirical, [Martin 2008](https://doi.org/10.1088/1742-6596/123/1/012033) | 20 % | as above, mass 1 to 3 | theory: isotope effect without accepted mechanism |
| ITPA scaling for metal walls (tokamak) | \(P_{LH}/S= \frac{2.18\cdot10^{-23}\,{n}^{1.08}\,{B}^{0.58}\,D}{\,{M}^{0.975}}\) | correlation | empirical, [Delabie 2026](https://doi.org/10.1088/1741-4326/ae39f2), [Delabie 2026](https://doi.org/10.1088/1741-4326/ae39f2) | 20 % | \(M\) \(1\) to \(3\), \(n\) \(2.00\cdot10^{19}\) to \(2.00\cdot10^{20}\), metal walls, density above the minimum, divertor factor 1 or 1.93 | theory: divertor effect not explained. **Disagreement:** with the poloidal field or current as variable ITER needs 117 to 142 MW instead of 80 MW |
| density of the lowest threshold (tokamak) | \(n_{min}= \frac{7.00\cdot10^{18}\,{I_p}^{0.34}\,{B}^{0.62}\,{R}^{0.4}}{\,{a}^{1.35}}\) | correlation | empirical, common knowledge | 20 % | electron heating, deuterium | theory: coupling of electrons and ions assumed |
| ion heat flux at the transition (tokamak) | \(Q_{i,LH}= 3.25\cdot10^{-23}\,{n}^{1.05}\,{B}^{0.68}\,{S}^{0.93}\) | correlation | empirical, common knowledge | factor 2 | deuterium, low density and high density branch together | experiment: two devices, ion flux from power balance |
| electric field at the transition (tokamak) | \(E_r= 6700\,B\) | causal | empirical, [Viezzer 2014](https://doi.org/10.1088/0741-3335/56/7/075018) | 20 % | depth of the well at the edge, E x B speed of 6.7 km/s | experiment: one device, a few discharges |
| heat sources less core radiation (tokamak) | \(P_{sep}= P_{\alpha,h}+P_{aux}+P_\Omega-P_{rad}\) | definition | definition | exact | steady state | inputs: radiation inside the separatrix |
| definition (tokamak) | \(f_{LH}= \frac{\,P_{sep}}{\,P_{LH}}\) | definition | definition | exact |  | nothing: definition |
| definition (tokamak) | \(\beta_{p,ped}= \frac{2\,p_{ped}\,\mu_0}{\,{B_\theta}^{2}}\) | definition | definition | exact |  | nothing: definition |
| width at the kinetic ballooning limit (tokamak) | \(\Delta_\psi= 0.076\,{\beta_{p,ped}}^{0.5}\) | constraint | derived, [Snyder 2011](https://doi.org/10.1088/0029-5515/51/10/103016), [Snyder 2009](https://doi.org/10.1063/1.3122146), [Knolker 2021](https://doi.org/10.1088/1741-4326/abe804) against, [Frassinetti 2021](https://doi.org/10.1088/1741-4326/abb79e) against | 20 % | \(\beta_{p,ped}\) \(0.05\) to \(0.6\), conventional aspect ratio, type I modes | theory: other modes and neutrals also set the gradient. **Disagreement:** coefficient 0.06 to 0.13 in JET with a metal wall and in TCV, 0.1 in AUG and JT-60U, exponent 1 in NSTX |
| peeling-ballooning limit at given width (tokamak) | \(\beta_{p,ped}= 2.7\,{\Delta_\psi}^{0.75}\) | constraint | derived, [Snyder 2011](https://doi.org/10.1088/0029-5515/51/10/103016) | factor 2 | low collisionality, shape of ITER. Exponent from stability scans, coefficient from the EPED prediction for ITER | inputs: shape, density and current profile left out of this power law |
| both limits together (tokamak) | \(p_{ped}= \frac{0.1112\,{B_\theta}^{2}}{\,\mu_0}\) | constraint | derived, [Snyder 2011](https://doi.org/10.1088/0029-5515/51/10/103016), [Luda 2021](https://doi.org/10.1088/1741-4326/ac3293), [Frassinetti 2021](https://doi.org/10.1088/1741-4326/abb79e) | 20 % | type I modes, coefficient for the ITER shape, poloidal field averaged over the surface | inputs: density, shape and separatrix values. **Disagreement:** below by up to a factor 2 at high gas puff on JET with a metal wall |
| thermal energy at the pedestal pressure (tokamak) | \(W_{ped}= 1.5\,p_{ped}\,V\) | definition | definition | exact |  | nothing: definition |
| regression for type I modes (tokamak) | \(\Delta W/W= \frac{6.80\cdot10^{6}\,{T_{edge}}^{0.03}\,{R}^{0.4}}{\,{n_{ped}}^{0.4}\,{\kappa}^{0.4}}\) | correlation | empirical, [Perillo 2026](https://doi.org/10.48550/arXiv.2608.21179) | factor 2 | \(R\) \(0.9\) to \(3\), type I modes, 0.5 to 14 percent of the stored energy | experiment: scatter from the distance to the H-mode threshold. **Disagreement:** collisionality orders neither type I nor small modes in the same data |
| size at the low collisionality of ITER (tokamak) | \(\Delta W_{ELM}= 0.15\,W_{ped}\) | correlation | empirical, [Perillo 2026](https://doi.org/10.48550/arXiv.2608.21179) against, [Knolker 2018](https://doi.org/10.1088/1741-4326/aace92) against | factor 2 | pedestal collisionality below 0.1, 0.15 to 0.2 of the pedestal energy, 0.03 to 0.05 above 1 | theory: collisionality may stand for density or distance to the threshold. **Disagreement:** collisionality not decisive in DIII-D and in the database of seven tokamaks |
| small modes at high separatrix density (tokamak) | `0.016*exp(-turbulence_parameter/2)` | correlation | empirical, [Perillo 2026](https://doi.org/10.48550/arXiv.2608.21179) | factor 2 | \(\alpha_t\) \(0.4\) to \(1.35\), quasi-continuous regime, high triangularity | experiment: few devices, no reactor pedestal at this separatrix density |
| definition of the fraction (tokamak) | \(\Delta W_{ELM}= \,\Delta W/W\,W\) | definition | definition | exact |  | nothing: definition |
| power balance of the modes (tokamak) | \(f_{ELM}= \frac{\,\alpha_{ELM}\,P_{sep}}{\,\Delta W_{ELM}}\) | constraint | empirical, common knowledge | 20 % | type I modes in steady state | inputs: share of the power, 0.2 to 0.4 |
| small modes (tokamak) | `46*exp(2.25*turbulence_parameter)` | correlation | empirical, [Perillo 2026](https://doi.org/10.48550/arXiv.2608.21179) | factor 2 | \(\alpha_t\) \(0.4\) to \(1.35\),  | experiment: fit to three devices |
| flux tube emptied at the pedestal top (tokamak) | \(\varepsilon_\parallel= 9.425\,R\,q\,p_{ped}\) | causal | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42), [Knolker 2018](https://doi.org/10.1088/1741-4326/aace92) | factor 2 | electron pressure half of the total, type I modes at an attached outer target | theory: size of the mode does not enter. **Disagreement:** measured values between 1 and 3 times the model |
| regression (tokamak) | \(\varepsilon_\parallel= 3.07\cdot10^{-15}\,{n_{ped}}^{0.75}\,{T_{edge}}^{0.98}\,{\Delta W/W}^{0.52}\,R\) | correlation | empirical, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | factor 2 | type I modes, AUG, JET, MAST | experiment: three devices |
| ion transit from the pedestal (tokamak) | \(\tau_\parallel= \frac{1.44\cdot10^{-5}\,R\,q\,{M}^{0.5}}{\,{T_{edge}}^{0.5}}\) | causal | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | 20 % | speed sqrt(2T/m) at the pedestal top | theory: free streaming with equal temperatures |
| regression of six tokamaks (tokamak) | \(\lambda_q= \frac{0.63}{\,{B_\theta}^{1.19}}\) | correlation | empirical, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42), [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) against, [Chang 2017](https://doi.org/10.1088/1741-4326/aa7efb) against | 20 % | \(B_\theta\) \(0.1\) to \(1.25\), \(R\) \(0.67\) to \(2.96\), attached H-mode between edge localised modes, low gas puff, poloidal field at the outer midplane | theory: the change to turbulent transport in larger devices is open. **Disagreement:** XGC1 and BOUT++ give 6 mm for ITER at 15 MA against 1 mm. TCV and detached or dense plasmas are broader |
| regression of ASDEX Upgrade and JET (tokamak) | \(\lambda_q= \frac{0.9\,{q}^{1.2}}{\,{B}^{0.7}}\) | correlation | empirical, [Eich 2013](https://doi.org/10.1016/j.jnucmat.2013.01.011) | 20 % | \(R\) \(1.65\) to \(2.96\), type I modes, no dependence on power and size, cylindrical safety factor | experiment: two devices with carbon walls |
| heuristic drift model (tokamak) | \(\lambda_q= \frac{8.746\,{P_{sep}}^{0.125}\,{S_\kappa}^{0.625}\,{a}^{2.125}\,{B}^{0.25}\,{M}^{0.4375}}{\,{I_p}^{1.125}\,R}\) | causal | derived, [Goldston 2012](https://doi.org/10.1088/0029-5515/52/1/013009) | 20 % | \(I_p\) \(0.4\) to \(4.5\), low gas puff, drift speed against half the sound speed, hydrogen isotopes, no impurities | theory: anomalous electron conduction assumed to fill the layer of the ion drift. **Disagreement:** broader at high separatrix density |
| definition (tokamak) | \(\alpha_t= \frac{3.00\cdot10^{-18}\,{q}^{2}\,R\,n_{sep}\,Z_{eff}}{\,{T_{sep}}^{2}}\) | definition | derived, [Eich 2020](https://doi.org/10.1088/1741-4326/ab7a66) | 5 % | deuterium with few impurities, cylindrical safety factor | nothing: definition within 10 percent |
| broadening by turbulence at high separatrix density (tokamak) | `0.63*poloidal_field**(-1.19)*(1+2.1*turbulence_parameter**1.7)` | correlation | empirical, [Eich 2020](https://doi.org/10.1088/1741-4326/ab7a66) | 20 % | \(\alpha_t\) \(0.1\) to \(1\), local law at a field of 0.5 T and a parameter of 0.5. Factor of the attached width from the regression of six devices | experiment: one device, width from the temperature length with assumed conduction. **Disagreement:** broadening comes with loss of confinement |
| integral width (tokamak) | \(\lambda_{int}= \lambda_q+1.64\,S\) | definition | derived, [Eich 2013](https://doi.org/10.1016/j.jnucmat.2013.01.011) | 5 % | exponential convoluted with a Gaussian | nothing: property of the fit function |
| power through the ring of the width (tokamak) | \(q_\parallel= \frac{159.15\,P_{sep}\,f_{out}\,B}{\,B_\theta\,R\,\lambda_q}\) | definition | derived, [Body 2025](https://doi.org/10.48550/arXiv.2504.05486) | 20 % | outer divertor, major radius of the midplane | inputs: width of the heat flux |
| power spread over the wetted ring (tokamak) | \(q_t= \frac{159.15\,P_{sep}\,f_{out}\,1-f_{rad}}{\,R\,\lambda_{int}\,f_x}\) | definition | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | 20 % | peak value, no gaps or misalignment of tiles | inputs: width and radiated fraction |
| definition | `1-sol_radiated_fraction` | definition | definition | exact |  | nothing: definition |
| half the way around the torus for q turns (tokamak) | \(L_\parallel= 3.142\,q\,R\) | definition | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | 20 % | single null, outer midplane to outer target | nothing: geometry, longer close to the X-point |
| island divertor (stellarator) | \(L_\parallel= \frac{3.142\,R}{\,\iota_i}\) | definition | derived, common knowledge, [Sharma 2006](https://doi.org/10.1088/0029-5515/46/4/s03) | factor 2 | half a turn around the island | inputs: island size and shear in the plasma with currents |
| Spitzer conduction along the field | \(T_{sep}= \frac{74.086\,{q_\parallel}^{0.2857}\,{L_\parallel}^{0.2857}}{\,{\kappa_0}^{0.2857}}\) | causal | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42), [Oliveira 2022](https://doi.org/10.1088/1741-4326/ac4cde) | 20 % | electron conduction, collisional, target temperature much lower. In stellarators with long field lines cross-field transport competes | inputs: heat flux, but only to the power 2/7 |
| pressure and heat balance to the target (tokamak) | \(T_t= \frac{8.13\cdot10^{41}\,M\,{q_\parallel}^{2}\,{1-f_{rad}}^{2}}{\,{\gamma}^{2}\,{n_{sep}}^{2}\,{T_{sep}}^{2}\,{1-f_{mom}}^{2}}\) | causal | derived, [Oliveira 2022](https://doi.org/10.1088/1741-4326/ac4cde) | factor 2 | inputs belong together: high momentum loss occurs only below 5 eV. equal temperatures of ions and electrons, sound speed at the target, fluid along the field, collisional | inputs: quadratic in heat flux and density, so errors double |
| pressure balance | \(n_t= \frac{0.5\,n_{sep}\,T_{sep}\,1-f_{mom}}{\,T_t}\) | causal | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | sound speed at the target, equal temperatures | inputs: loss of momentum to neutrals |
| loss of momentum to neutrals (tokamak) | `1.3*(1-exp(-target_temperature/1.8))**1.6` | causal | empirical, common knowledge | factor 2 | \(T_t\) \(0.5\) to \(100\), exponent at 5 eV, strong loss below 5 eV | theory: fit to code results and measurements, not a derivation |
| Bohm speed | \(c_t= \frac{1.38\cdot10^{4}\,{T_t}^{0.5}}{\,{M}^{0.5}}\) | constraint | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | equal temperatures, isothermal flow | theory: kinetic closure of the ion temperature |
| drop of a floating sheath | `0.5*log(ion_mass*proton_mass/(4*pi*electron_mass))` | constraint | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | equal temperatures, no secondary emission, no net current. Coefficient and exponent for deuterium | theory: secondary electrons lower it |
| energy per ion that reaches the wall | `4.5+floating_potential` | causal | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | 2 for electrons, 2.5 for ions at equal temperature, no secondary emission | experiment: 5 to 9 from probes and thermography, partly below the theory. **Disagreement:** values below 5 from probes in several tokamaks |
| flux at the sound speed | \(\Gamma_t= \,n_t\,c_t\) | definition | definition | exact |  | nothing: definition |
| part of the upstream flux that is left | \(q_{\parallel t}= \,q_\parallel\,1-f_{rad}\) | definition | definition | 20 % |  | inputs: spreading into the private region is left out |
| heat flux through the sheath | \(q_{\parallel t}= 1.60\cdot10^{-25}\,\gamma\,\Gamma_t\,T_t\) | constraint | definition | exact | heat flux at the target, without recombination energy | nothing: definition of the transmission factor |
| acceleration in the sheath | \(E_i= 5\,T_t\) | causal | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | ion charge 1: 2 T from the flow and 3 T from the sheath. For charge Z the factor is 2+3Z | theory: spread of the energy and collisions in the magnetic sheath |
| diffusion against loss along the field | \(\lambda_n= \frac{1000\,{D_{SOL}}^{0.5}\,{L_\parallel}^{0.5}}{\,{c_{s}}^{0.5}}\) | causal | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) against | factor 2 | no ionisation in the layer, density decay | theory: transport by filaments is not diffusive. **Disagreement:** flat profiles with filaments need a diffusivity that rises with radius |
| sound speed at the separatrix | \(c_{s}= \frac{1.38\cdot10^{4}\,{T_{sep}}^{0.5}}{\,{M}^{0.5}}\) | definition | definition | exact |  | nothing: definition, equal temperatures |
| gyroradius at the sound speed | \(\rho_s= \frac{1.02\cdot10^{-4}\,{T_{sep}}^{0.5}\,{M}^{0.5}}{\,B}\) | definition | definition | exact |  | nothing: definition with the electron temperature |
| filament limited by the sheath (tokamak) | \(v_b= \frac{2\,c_{s}\,L_\parallel\,{\rho_s}^{2}}{\,R\,{\delta_b}^{2}}\) | causal | derived, [D'Ippolito 2004](https://doi.org/10.1002/ctpp.200410030) | factor 2 | curvature of one sign as in a tokamak, filament larger than the critical size, attached plasma | theory: isolated filament without background. **Disagreement:** background plasma and neutrals change size and speed |
| filament limited by inertia (tokamak) | \(v_b= \frac{1.414\,c_{s}\,{\delta_b}^{0.5}}{\,{R}^{0.5}}\) | causal | derived, [Krasheninnikov 2020](https://doi.org/10.1007/978-3-030-49594-7) | factor 2 | curvature of one sign as in a tokamak, filament smaller than the critical size, or detached from the sheath | theory: isolated filament without background |
| size of the most stable filament | \(\delta_b= \frac{1.149\,{L_\parallel}^{0.4}\,{\rho_s}^{0.8}}{\,{R}^{0.2}}\) | causal | derived, [Carralero 2015](https://doi.org/10.1103/physrevlett.115.215002) | factor 2 | equal speeds of both limits | theory: isolated filament without background |
| separatrix density from the neutral pressure in the divertor (tokamak) | \(n_{sep}= 2.65\cdot10^{19}\,{p_0}^{0.31}\) | correlation | empirical, [Luda 2020](https://doi.org/10.1088/1741-4326/ab6c77), [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | 20 % | \(p_0\) \(0.3\) to \(10\), ASDEX Upgrade H-modes | experiment: fitted on ASDEX Upgrade, depends on the closure of the divertor. **Disagreement:** ITER with its closed divertor is expected to saturate |
| degree of detachment (tokamak) | `6.5*separatrix_power/(major_radius*divertor_pressure*integral_power_width*(1+impurity_efficiency*divertor_impurity))` | correlation | empirical, [Body 2025](https://doi.org/10.48550/arXiv.2504.05486) | 20 % | \(P_{sep}\) \(1\) to \(15\), 1 is partial detachment. Efficiency 18 nitrogen, 45 neon, 90 argon. Exponents of the impurity at 4 percent nitrogen | theory: explained by an extended conduction model, size dependence hardly tested. **Disagreement:** mixed seeding gives 32 for neon and 188 for argon |
| impurity needed for partial detachment (tokamak) | `max(0,(6.5*separatrix_power/(major_radius*divertor_pressure*integral_power_width)-1)/impurity_efficiency)` | constraint | derived, [Body 2025](https://doi.org/10.48550/arXiv.2504.05486) | factor 2 | detachment parameter 1. Exponents at 4 percent nitrogen | inputs: difference of two terms, no power law away from 4 percent and therefore not used in chains |
| nitrogen at a target temperature of 4 eV (tokamak) | \(c_{Z,div}= \frac{6.28\cdot10^{43}\,{q_\parallel}^{1.59}}{\,{n_{sep}}^{2.457}\,{L_\parallel}^{0.883}}\) | causal | simulated, [Henderson 2021](https://doi.org/10.1016/j.nme.2021.101000) against, [Henderson 2021](https://doi.org/10.1016/j.nme.2021.101000) | factor 3.13, measured | \(q_\parallel\) \(250\) to \(800\), \(n_{sep}\) \(2.00\cdot10^{19}\) to \(4.00\cdot10^{19}\), \(L_\parallel\) \(15\) to \(30\), spreading by 2.75 in the divertor. The power law follows the program within 7 percent above 2.5 percent nitrogen, below it is too high by up to 40 percent | theory: heat flux width and spreading in detached plasmas. **Disagreement:** concentration 3.6 to 5.3 times above ASDEX Upgrade, 1.1 to 1.6 times above JET |
| nitrogen at detachment (tokamak) | \(c_{Z,div}\propto \frac{\,{P_{sep}}^{1.19}}{\,{n_{sep}}^{2.77}}\) | correlation | empirical, [Henderson 2021](https://doi.org/10.1016/j.nme.2021.101000) | 20 % | \(n_{sep}\) \(1.50\cdot10^{19}\) to \(5.00\cdot10^{19}\), nitrogen, partial detachment, power to the outer divertor | experiment: size dependence unknown, coefficient not read |
| radiation against conduction along the field (tokamak) | \(c_{Z,div}= \frac{5.00\cdot10^{11}\,{q_\parallel}^{2}}{\,\kappa_0\,{n_{sep}}^{2}\,{T_{sep}}^{2}\,L_{INT}}\) | causal | derived, [Body 2025](https://doi.org/10.48550/arXiv.2504.05486) against | factor 10 | all power radiated at constant pressure, equal impurity fraction along the field | theory: no cross-field spreading, no convection, no neutral losses. **Disagreement:** factor 5.5 above ASDEX Upgrade, 2.9 above JET and 4.3 above SOLPS |
| the same with the upstream temperature inserted (tokamak) | \(c_{Z,div}= \frac{9.11\cdot10^{7}\,{q_\parallel}^{1.429}}{\,{L_\parallel}^{0.5714}\,{\kappa_0}^{0.4286}\,{n_{sep}}^{2}\,L_{INT}}\) | causal | derived, [Henderson 2021](https://doi.org/10.1016/j.nme.2021.101000) | factor 10 | as before | theory: as before |
| impurity enrichment in the divertor (tokamak) | \(\eta_Z= \frac{41}{\,{Z_z}^{0.5}\,{p_0}^{0.4}\,{E_{iz,Z}/E_{iz,H}}^{5.8}}\) | correlation | empirical, [Kallenbach 2024](https://doi.org/10.1088/1741-4326/ad3139) | factor 2 | \(p_0\) \(0.5\) to \(8\), ASDEX Upgrade, H-mode | experiment: one device |
| tungsten in a burning core | \(L_Z= 5.00\cdot10^{-32}\) | causal | empirical, [Puetterich 2010](https://doi.org/10.1088/0029-5515/50/2/025012) | 20 % | \(T_e\) \(10\) to \(20\), tungsten at 10 to 20 keV, constant within a factor 1.5. Peak 2e-31 to 3e-31 near 1 to 2 keV | inputs: ionisation balance and excitation rates |
| balance of fusion and helium loss | \(c_{He}= 0.25\,n\tau_E\,\langle\sigma v\rangle\,\rho_*^{He}\,{f_{DT}}^{2}\) | constraint | derived, [Puetterich 2019](https://doi.org/10.1088/1741-4326/ab0384) | 5 % | equal parts of deuterium and tritium, flat profiles | inputs: residence time of helium |
| balance of fusion and pumping | \(c_{He}= \frac{7.34\cdot10^{-4}\,P_{fus}}{\,p_0\,S_p\,\eta_Z}\) | constraint | derived, common knowledge | factor 2 | gas of deuterium and tritium molecules at 300 K, one helium per two electrons of fuel gas | inputs: enrichment of helium in the divertor, 0.2 to 1 |
| largest xenon content with burn | `4.6e-4*(15.2-helium_time_ratio)/10.2` | constraint | derived, [Puetterich 2019](https://doi.org/10.1088/1741-4326/ab0384) | 20 % | exponent at 5. Linear between the printed values at 5 and 15.2, the line itself is an interpolation | inputs: cooling factors, profiles |
| threshold for light projectiles | `surface_binding_energy*(1+5.7*mass_ratio_projectile)*(1+mass_ratio_projectile)**2/(4*mass_ratio_projectile)` | causal | empirical, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | 20 % | mass ratio below 0.2. Exponent at 0.011, deuterium on tungsten: 217 eV | experiment: clean surfaces, normal incidence |
| argon on tungsten at 10 eV | \(Y= 1.08\cdot10^{-4}\,{E_i}^{1.5}\) | causal | empirical, common knowledge | factor 2 | \(E_i\) \(80\) to \(300\), exponent rough, above 80 eV. Light impurities, not fuel ions, erode tungsten below 40 eV | inputs: charge state, angle, roughness |
| net erosion | \(v_{er}= \frac{\,Y\,\Gamma_\perp\,1-f_{re}}{\,n_W}\) | definition | definition | exact | flux of the eroding species | nothing: definition |
| definition | `1-redeposited_fraction` | definition | definition | exact |  | nothing: definition |
| ionisation length of recycled neutrals | \(\lambda_0= \frac{6.00\cdot10^{17}}{\,n}\) | causal | derived, [Krieger 2025](https://doi.org/10.1088/1741-4326/adaf42) | factor 2 | atoms of a few eV with charge exchange, edge temperature 50 to 1000 eV | inputs: mix of molecules and charge exchange neutrals. **Disagreement:** pedestal width does not follow it |
| charge exchange of rotating ions | \(\nu_{cx}= 3.00\cdot10^{-14}\,n_0\) | causal | derived, common knowledge | factor 2 | 100 eV to 1 keV, neutrals at rest, edge only | inputs: neutral density at the edge is known to an order of magnitude |
| ablation by electrons of the plasma | \(\lambda_p/a= \frac{2.61\cdot10^{-3}\,{N_p}^{0.1852}\,{v_p}^{0.3333}}{\,{T_e}^{0.5556}\,{n}^{0.1111}}\) | correlation | empirical, [Damm 2026](https://doi.org/10.1088/1741-4326/ae2a4f), [Hoshino 2006](https://doi.org/10.1585/pfr.1.033), [Hoshino 2006](https://doi.org/10.1585/pfr.1.033) against | factor 1.32, measured | density and temperature linear in the minor radius, central values, few fast ions | theory: fast ions, profiles that are not linear, drift of the ablated plasma that moves the deposition. **Disagreement:** depth 1.8 times larger from the inside in ASDEX Upgrade, 0.7 times with fast ions in LHD |
| definition | `1-recycling_coefficient` | definition | definition | exact |  | nothing: definition |
| decay of the density without fuelling | \(\tau_p^*= \frac{\,\tau_p}{\,1-R_c}\) | definition | derived, [Stangeby 2000](https://doi.org/10.1201/9780367801489) | factor 2 | recycled ions reach the core as well as the first ones | inputs: recycling is close to 1 and drifts with the wall |
| radiation on the first wall | \(q_{w}= \frac{\,P_{rad}\,f_{pk}}{\,S}\) | definition | definition | exact | surface of the plasma for that of the wall | inputs: peaking near the X-point and gas valves |
| heat factor of the thermal quench (tokamak) | \(F_{TQ}= \frac{\,W\,f_{TQ}}{\,A_{TQ}\,{\tau_{TQ}}^{0.5}}\) | definition | definition | exact | energy over area and square root of the duration | inputs: area and duration unknown within a factor 3 to 10 |
| surface heated by a constant flux | \(F_{melt}= 8.86\cdot10^{-7}\,e_w\,\Delta T_m\) | causal | derived, [Sweeney 2020](https://doi.org/10.1017/s0022377820001129) | 5 % | semi-infinite wall, constant flux. Shorter peaks lower it | theory: constant properties, no vapour shield |
| observed threshold of runaway electrons (tokamak) | \(E_{on}= 7\,E_c\) | correlation | empirical, [Granetz 2014](https://doi.org/10.1063/1.4886802), [Liu 2018](https://doi.org/10.1103/PhysRevLett.120.265001) | factor 2 | quiet flat top. 4.5 to 5 on C-Mod and KSTAR, 8.5 on FTU, 10 to 12 on DIII-D and TEXTOR. Onset depends on the detector | theory: waves and synchrotron radiation add friction. **Disagreement:** collisional theory gives 1 |
| island divertor of W7-X (stellarator) | \(A_w= 0.7\,{P_{sep}}^{0.44}\) | correlation | empirical, [Niemann 2020](https://doi.org/10.1088/1741-4326/ab937a) | 20 % | \(P_{sep}\) \(1\) to \(4\), helium plasmas, standard configuration, attached. No dependence on density and radiated fraction. No size scaling | theory: transport across the island unknown. experiment: one device. **Disagreement:** models of the width with conduction give an exponent near 1/8 |
| power over wetted area (stellarator) | \(q_t= \frac{\,P_{sep}\,1-f_{rad}}{\,A_w}\) | definition | derived, [Niemann 2020](https://doi.org/10.1088/1741-4326/ab937a) | 20 % | peak value with equal load on all divertor modules | inputs: load differs between modules because of error fields |
| probes at the outer midplane of W7-X (stellarator) | \(\lambda_q= 11.5\) | correlation | empirical, [Sunn Pedersen 2019](https://doi.org/10.1088/1741-4326/ab280f) | 20 % | attached, connection length 100 to 400 m | experiment: one device, no published exponents |
| helical divertor of LHD (stellarator) | \(w_t= 10\) | correlation | empirical, [Hayashi 2021](https://doi.org/10.1016/j.fusengdes.2021.112235) | factor 2 | 10 MW of beams, 5 to 10 MW m^-2 on the strike line. A channel of 30 mm next to it takes about 1 MW m^-2 | experiment: one plasma, no scan |
| second stability closed at the edge (tokamak) | \(-\delta_c= 0.15\) | causal | empirical, [Nelson 2024](https://doi.org/10.1088/1361-6587/ad6a83) | 20 % | mean triangularity below -0.15 at any heating power in DIII-D | experiment: one device, shape and shear of a reactor differ |
