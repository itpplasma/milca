---
title: Turbulence and confinement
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
    gyrobohm_diffusivity["gyro-Bohm diffusivity rho_i^2 v_Ti/a"]:::firm
    bohm_diffusivity["Bohm diffusivity T/(16 e B)"]:::firm
    heat_diffusivity["effective heat diffusivity"]:::sand
    heat_pulse_diffusivity["diffusivity of a heat pulse"]:::fair
    growth_rate["linear growth rate of the dominant drift instability"]:::sand
    itg_threshold["critical gradient R/L_Ti of ion temperature gradient modes"]:::sand
    tem_threshold["critical gradient R/L_Te of trapped electron modes"]:::sand
    etg_threshold["critical gradient R/L_Te of electron temperature gradient modes"]:::fair
    zonal_residual["part of a zonal flow left after collisionless damping"]:::fair
    stiffness["sensitivity d ln q/d ln (R/L_T) of the heat flux to the gradient"]:::sand
    exb_shear["shearing rate of the E x B flow"]:::sand
    net_growth_rate["growth rate reduced by flow shear"]:::fair
    barrier_parameter["gyroradius rho_s over temperature gradient length"]:::firm
    heat_flux["heat flux through a flux surface"]:::firm
    temperature_peaking["core over edge temperature"]:::firm
    stored_energy["stored energy"]:::firm
    beta["volume average of the plasma beta"]:::firm
    ion_temperature["ion temperature"]:::firm
    electron_temperature["electron temperature"]:::fair
    triple_product["density times temperature times confinement time"]:::firm
    momentum_diffusivity["diffusivity of the toroidal momentum"]:::firm
    prandtl_number["momentum over ion heat diffusivity"]:::fair
    momentum_pinch["inward momentum pinch -R V/chi_phi"]:::fair
    particle_diffusivity["particle diffusivity"]:::sand
    density_gradient["normalised density gradient R/L_n"]:::firm
    density_peaking["central over mean electron density"]:::firm
    particle_time["particle confinement time without recycling"]:::sand
    impurity_diffusivity["impurity diffusivity"]:::sand
    gyrofrequency["ion gyrofrequency"]:::firm
    normalized_confinement["confinement time times ion gyrofrequency"]:::sand
    confinement_time["energy confinement time"]:::fair
    confinement_time_pedestal["pedestal energy over the loss power"]:::fair
    confinement_time_core["thermal energy above the pedestal over the loss power"]:::fair
    shaping_factor["safety factor at 95 % of the flux over the cylindrical one"]:::firm
    h98["confinement time over IPB98(y,2)"]:::firm
    shear_geometry_factor["factor of the inverse aspect ratio with shear"]:::firm
    shearless_geometry_factor["factor of the major radius without shear"]:::firm
    confinement_time_shear["confinement time of the law for devices with shear"]:::sand
    confinement_time_shearless["confinement time of the law for shearless devices"]:::sand
    configuration_factor["confinement time over ISS04"]:::firm
    fast_ion_threshold_gain["rise of the critical ion temperature gradient by fast ions"]:::fair
    itg_threshold_fast["critical gradient R/L_Ti with fast ions"]:::firm
    fast_ion_flux_ratio["ion heat flux with fast ions over that without at the same gradients"]:::sand
    impurity_time["confinement time of a trace impurity in the core"]:::sand
    hdh_density["density above which the high density H-mode without accumulation starts"]:::sand
    tungsten_peaking["tungsten density at 0.1 over that at half radius"]:::sand
    ion_mass["mean ion mass"]:::input
    ion_mass -->|"0.5"| gyrobohm_diffusivity
    ion_temperature -->|"1.5"| gyrobohm_diffusivity
    magnetic_field["magnetic field on axis"]:::input
    magnetic_field -->|"-2"| gyrobohm_diffusivity
    minor_radius["minor radius"]:::input
    minor_radius -->|"-1"| gyrobohm_diffusivity
    ion_temperature -->|"1"| bohm_diffusivity
    magnetic_field -->|"-1"| bohm_diffusivity
    gyrobohm_diffusivity -->|"1"| heat_diffusivity
    safety_factor["safety factor"]:::input
    safety_factor -->|"1.5"| heat_diffusivity
    minor_radius -->|"0.5"| heat_diffusivity
    major_radius["major radius"]:::input
    major_radius -->|"-0.5"| heat_diffusivity
    heat_diffusivity -->|"1"| heat_pulse_diffusivity
    stiffness -->|"1"| heat_pulse_diffusivity
    ion_thermal_speed["ion thermal speed sqrt(2 T/m)"]:::input
    ion_thermal_speed -->|"1"| growth_rate
    major_radius -->|"-1"| growth_rate
    ion_temperature -->|"0.5"| itg_threshold
    electron_temperature -->|"-0.5"| itg_threshold
    magnetic_shear["magnetic shear"]:::input
    magnetic_shear -->|"0.5"| itg_threshold
    safety_factor -->|"-0.5"| itg_threshold
    magnetic_shear -->|"0.54"| tem_threshold
    density_gradient -->|"-0.53"| tem_threshold
    aspect_ratio["aspect ratio"]:::input
    aspect_ratio -->|"0.32"| tem_threshold
    effective_charge["effective ion charge"]:::input
    effective_charge -->|"0.6"| etg_threshold
    electron_temperature -->|"0.6"| etg_threshold
    ion_temperature -->|"-0.6"| etg_threshold
    magnetic_shear -->|"0.42"| etg_threshold
    safety_factor -->|"-0.42"| etg_threshold
    safety_factor -->|"-1.86"| zonal_residual
    aspect_ratio -->|"-0.46"| zonal_residual
    aspect_ratio -->|"0"| zonal_residual
    temperature_gradient["normalised temperature gradient R/L_T"]:::input
    temperature_gradient -->|"-2.7"| stiffness
    itg_threshold -->|"2.7"| stiffness
    electric_field["radial electric field"]:::input
    electric_field -->|"1"| exb_shear
    magnetic_field -->|"-1"| exb_shear
    minor_radius -->|"-1"| exb_shear
    growth_rate -->|"+"| net_growth_rate
    exb_shear -->|"+"| net_growth_rate
    normalized_gyroradius["gyroradius over minor radius"]:::input
    normalized_gyroradius -->|"1"| barrier_parameter
    temperature_gradient -->|"1"| barrier_parameter
    aspect_ratio -->|"-1"| barrier_parameter
    heating_power["power that heats the plasma"]:::input
    heating_power -->|"1"| heat_flux
    surface_area["plasma surface"]:::input
    surface_area -->|"-1"| heat_flux
    temperature_gradient -->|"1.3"| temperature_peaking
    aspect_ratio -->|"-1.3"| temperature_peaking
    heating_power -->|"1"| stored_energy
    confinement_time -->|"1"| stored_energy
    stored_energy -->|"1"| beta
    magnetic_field -->|"-2"| beta
    volume["plasma volume"]:::input
    volume -->|"-1"| beta
    stored_energy -->|"1"| ion_temperature
    density["electron density"]:::input
    density -->|"-1"| ion_temperature
    volume -->|"-1"| ion_temperature
    ion_temperature -->|"1"| electron_temperature
    heating_power -->|"1"| triple_product
    confinement_time -->|"2"| triple_product
    volume -->|"-1"| triple_product
    prandtl_number -->|"1"| momentum_diffusivity
    heat_diffusivity -->|"1"| momentum_diffusivity
    collisionality["collision frequency over bounce frequency"]:::input
    collisionality -->|"0"| prandtl_number
    density_gradient -->|"0"| prandtl_number
    safety_factor -->|"0"| prandtl_number
    density_gradient -->|"0.63"| momentum_pinch
    heat_diffusivity -->|"1"| particle_diffusivity
    particle_pinch["inward particle pinch -R V/D"]:::input
    particle_pinch -->|"1"| density_gradient
    collisionality -->|"-0.09"| density_peaking
    beta -->|"-0.06"| density_peaking
    confinement_time -->|"1"| particle_time
    heat_diffusivity -->|"1"| impurity_diffusivity
    magnetic_field -->|"1"| gyrofrequency
    ion_mass -->|"-1"| gyrofrequency
    normalized_gyroradius -->|"-1.97"| normalized_confinement
    beta -->|"0.12"| normalized_confinement
    collisionality -->|"-0.426"| normalized_confinement
    safety_factor -->|"-1.03"| normalized_confinement
    triangularity_factor["one plus triangularity"]:::input
    triangularity_factor -->|"0.14"| normalized_confinement
    elongation["elongation"]:::input
    elongation -->|"1.89"| normalized_confinement
    ion_mass -->|"0.62"| normalized_confinement
    plasma_current["plasma current"]:::input
    plasma_current -->|"0.93"| confinement_time
    magnetic_field -->|"0.15"| confinement_time
    density -->|"0.41"| confinement_time
    heating_power -->|"-0.69"| confinement_time
    major_radius -->|"1.97"| confinement_time
    elongation -->|"0.78"| confinement_time
    aspect_ratio -->|"-0.58"| confinement_time
    ion_mass -->|"0.19"| confinement_time
    plasma_current -->|"1.57"| confinement_time_pedestal
    magnetic_field -->|"0.24"| confinement_time_pedestal
    density -->|"0.05"| confinement_time_pedestal
    heating_power -->|"-0.84"| confinement_time_pedestal
    major_radius -->|"1.41"| confinement_time_pedestal
    elongation -->|"1.74"| confinement_time_pedestal
    aspect_ratio -->|"2.13"| confinement_time_pedestal
    ion_mass -->|"0.2"| confinement_time_pedestal
    shaping_factor -->|"2.46"| confinement_time_pedestal
    plasma_current -->|"0.87"| confinement_time_core
    magnetic_field -->|"0.04"| confinement_time_core
    density -->|"0.46"| confinement_time_core
    heating_power -->|"-0.67"| confinement_time_core
    major_radius -->|"1.94"| confinement_time_core
    elongation -->|"0.13"| confinement_time_core
    aspect_ratio -->|"-1.24"| confinement_time_core
    ion_mass -->|"0.25"| confinement_time_core
    safety_factor -->|"1"| shaping_factor
    major_radius -->|"1"| shaping_factor
    plasma_current -->|"1"| shaping_factor
    elongation -->|"-1"| shaping_factor
    minor_radius -->|"-2"| shaping_factor
    magnetic_field -->|"-1"| shaping_factor
    confinement_time -->|"1"| h98
    plasma_current -->|"-0.93"| h98
    magnetic_field -->|"-0.15"| h98
    density -->|"-0.41"| h98
    heating_power -->|"0.69"| h98
    major_radius -->|"-1.97"| h98
    elongation -->|"-0.78"| h98
    aspect_ratio -->|"0.58"| h98
    ion_mass -->|"-0.19"| h98
    minor_radius -->|"2.21"| confinement_time
    major_radius -->|"0.65"| confinement_time
    heating_power -->|"-0.59"| confinement_time
    density -->|"0.51"| confinement_time
    magnetic_field -->|"0.83"| confinement_time
    rotational_transform["rotational transform over 2 pi"]:::input
    rotational_transform -->|"0.4"| confinement_time
    aspect_ratio -->|"-1"| shear_geometry_factor
    major_radius -->|"1"| shearless_geometry_factor
    minor_radius -->|"2.53"| confinement_time_shear
    major_radius -->|"0.97"| confinement_time_shear
    heating_power -->|"-0.6"| confinement_time_shear
    density -->|"0.45"| confinement_time_shear
    magnetic_field -->|"0.67"| confinement_time_shear
    rotational_transform -->|"0.5"| confinement_time_shear
    shear_geometry_factor -->|"1"| confinement_time_shear
    minor_radius -->|"2.24"| confinement_time_shearless
    major_radius -->|"0.64"| confinement_time_shearless
    heating_power -->|"-0.66"| confinement_time_shearless
    density -->|"0.57"| confinement_time_shearless
    magnetic_field -->|"1.03"| confinement_time_shearless
    rotational_transform -->|"0.37"| confinement_time_shearless
    shearless_geometry_factor -->|"-1"| confinement_time_shearless
    confinement_time -->|"1"| configuration_factor
    minor_radius -->|"-2.28"| configuration_factor
    major_radius -->|"-0.64"| configuration_factor
    heating_power -->|"0.61"| configuration_factor
    density -->|"-0.54"| configuration_factor
    magnetic_field -->|"-0.84"| configuration_factor
    rotational_transform -->|"-0.41"| configuration_factor
    fast_pressure_ratio["alpha pressure over thermal pressure"]:::input
    fast_pressure_ratio -->|"+"| fast_ion_threshold_gain
    itg_threshold -->|"1"| itg_threshold_fast
    fast_ion_threshold_gain -->|"1"| itg_threshold_fast
    auxiliary_power["external heating power absorbed by the plasma"]:::input
    auxiliary_power -->|"-0.4"| impurity_time
    density -->|"0.2"| impurity_time
    heating_power -->|"0.306"| hdh_density
    electron_heat_fraction["electron heat flux over total heat flux near the axis"]:::input
    electron_heat_fraction -->|"-1.3"| tungsten_peaking
```

## Quantities

| Quantity | Symbol | Unit | Tokamak | Stellarator | Measured to | By |
|---|---|---|---|---|---|---|
| Bohm diffusivity T/(16 e B) | \(\chi_B\) | m^2 s^-1 | \(5\) to \(500\) | \(5\) to \(500\) | - |  |
| gyro-Bohm diffusivity rho_i^2 v_Ti/a | \(\chi_{gB}\) | m^2 s^-1 | \(0.1\) to \(50\) | \(0.1\) to \(50\) | - |  |
| ion gyrofrequency | \(\omega_{ci}\) | s^-1 | \(3.00\cdot10^{7}\) to \(1.00\cdot10^{9}\) | \(3.00\cdot10^{7}\) to \(1.00\cdot10^{9}\) | - |  |
| confinement time times ion gyrofrequency | \(\omega_{ci}\tau_E\) | 1 | \(1.00\cdot10^{5}\) to \(3.00\cdot10^{9}\) | \(1.00\cdot10^{5}\) to \(3.00\cdot10^{9}\) | 20 % | from confinement time and field |
| linear growth rate of the dominant drift instability | \(\gamma\) | s^-1 | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{6}\) | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{6}\) | - |  |
| growth rate reduced by flow shear | \(\gamma_{net}\) | s^-1 | \(1000\) to \(1.00\cdot10^{6}\) | \(1000\) to \(1.00\cdot10^{6}\) | - |  |
| shearing rate of the E x B flow | \(\gamma_E\) | s^-1 | \(1000\) to \(1.00\cdot10^{6}\) | \(1000\) to \(1.00\cdot10^{6}\) | factor 2 | derivative of the electric field |
| part of a zonal flow left after collisionless damping | \(R_{ZF}\) | 1 | \(0.01\) to \(0.5\) | \(1.00\cdot10^{-3}\) to \(0.5\) | - |  |
| critical gradient R/L_Ti of ion temperature gradient modes | \((R/L_{Ti})_c\) | 1 | \(3\) to \(8\) | \(3\) to \(15\) | factor 2 | offset of the flux in a scan of the heating |
| critical gradient R/L_Te of trapped electron modes | \((R/L_{Te})_c\) | 1 | \(2\) to \(8\) | - | factor 2 | jump of the heat pulse diffusivity |
| critical gradient R/L_Te of electron temperature gradient modes | \((R/L_{Te})_c^{ETG}\) | 1 | \(3\) to \(15\) | \(3\) to \(20\) | - |  |
| normalised density gradient R/L_n | \(R/L_n\) | 1 | \(0.2\) to \(8\) | \(0.2\) to \(15\) | factor 2 | derivative of a fitted profile |
| sensitivity d ln q/d ln (R/L_T) of the heat flux to the gradient | \(S_T\) | 1 | \(1.5\) to \(15\) | \(1.5\) to \(15\) | factor 2 | heat pulses, scans of the deposition |
| heat flux through a flux surface | \(q_h\) | W m^-2 | \(1.00\cdot10^{4}\) to \(1.00\cdot10^{6}\) | \(1.00\cdot10^{4}\) to \(5.00\cdot10^{5}\) | 20 % | power balance |
| diffusivity of a heat pulse | \(\chi^{HP}\) | m^2 s^-1 | \(0.5\) to \(30\) | \(0.5\) to \(30\) | factor 2 | modulated heating |
| core over edge temperature | \(T_0/T_{ped}\) | 1 | \(1.5\) to \(6\) | \(2\) to \(10\) | 5 % | Thomson scattering, charge exchange |
| momentum over ion heat diffusivity | \(Pr\) | 1 | \(0.2\) to \(2\) | - | factor 2 | modulated beam torque |
| inward momentum pinch -R V/chi_phi | \(-RV_\varphi/\chi_\varphi\) | 1 | \(1\) to \(10\) | - | factor 2 | modulated beam torque |
| inward particle pinch -R V/D | \(-RV/D\) | 1 | \(0.2\) to \(5\) | \(-3\) to \(5\) | factor 2 | gas modulation, source-free profiles |
| central over mean electron density | \(n_0/\langle n\rangle\) | 1 | \(1\) to \(2\) | \(0.8\) to \(2\) | 5 % | interferometry, Thomson scattering |
| impurity diffusivity | \(D_Z\) | m^2 s^-1 | \(0.1\) to \(5\) | \(0.1\) to \(5\) | factor 2 | laser blow-off |
| particle confinement time without recycling | \(\tau_p\) | s | \(0.01\) to \(20\) | \(0.01\) to \(20\) | factor 10 | source of neutrals and content |
| confinement time over IPB98(y,2) | \(H_{98}\) | 1 | \(0.5\) to \(1.8\) | - | 20 % | stored energy over power |
| confinement time over ISS04 | \(f_{ren}\) | 1 | - | \(0.3\) to \(1.5\) | 20 % | stored energy over power |
| one plus triangularity | \(1+\delta\) | 1 | \(0.4\) to \(1.6\) | - | 20 % | equilibrium reconstruction |
| thermal energy above the pedestal over the loss power | \(\tau_{core}\) | s | \(5.00\cdot10^{-3}\) to \(4\) | - | 20 % | profiles inside the pedestal |
| pedestal energy over the loss power | \(\tau_{ped}\) | s | \(2.00\cdot10^{-3}\) to \(2\) | - | 20 % | pedestal pressure times volume |
| safety factor at 95 % of the flux over the cylindrical one | \(F_q\) | 1 | \(1\) to \(2.5\) | - | 5 % | equilibrium reconstruction |
| factor of the inverse aspect ratio with shear | \(g_s\) | 1 | - | \(1\) to \(2\) | - |  |
| factor of the major radius without shear | \(g_0\) | 1 | - | \(1\) to \(4.8\) | - |  |
| confinement time of the law for devices with shear | \(\tau_s\) | s | - | \(1.00\cdot10^{-3}\) to \(4\) | - |  |
| confinement time of the law for shearless devices | \(\tau_0\) | s | - | \(1.00\cdot10^{-3}\) to \(4\) | - |  |
| density times temperature times confinement time | \(nT\tau_E\) | m^-3 keV s | \(1.00\cdot10^{17}\) to \(5.00\cdot10^{21}\) | \(1.00\cdot10^{17}\) to \(5.00\cdot10^{21}\) | 20 % | profiles and stored energy |
| gyroradius rho_s over temperature gradient length | \(\rho_T^*\) | 1 | \(2.00\cdot10^{-3}\) to \(0.05\) | - | 20 % | derivative of a fitted profile |
| rise of the critical ion temperature gradient by fast ions | \(G_f\) | 1 | \(1\) to \(1.5\) | \(1\) to \(1.3\) | - |  |
| critical gradient R/L_Ti with fast ions | \((R/L_{Ti})_{c,f}\) | 1 | \(3\) to \(12\) | \(3\) to \(18\) | factor 2 | offset of the flux in a scan of the heating |
| ion heat flux with fast ions over that without at the same gradients | \(q_f/q_0\) | 1 | \(0.05\) to \(1\) | \(0.2\) to \(1\) | - |  |
| confinement time of a trace impurity in the core | \(\tau_I\) | s | - | \(0.02\) to \(1\) | 20 % | decay of the radiation after laser blow-off |
| density above which the high density H-mode without accumulation starts | \(n_{HDH}\) | m^-3 | - | \(1.30\cdot10^{20}\) to \(5.00\cdot10^{20}\) | 5 % | density ramp, impurity radiation |
| electron heat flux over total heat flux near the axis | \(Q_e/Q\) | 1 | \(0.1\) to \(0.9\) | - | 20 % | power balance |
| tungsten density at 0.1 over that at half radius | \(n_W(0.1)/n_W(0.5)\) | 1 | \(0.5\) to \(10\) | - | 20 % | soft X-ray and vacuum ultraviolet spectroscopy |

## Relations

| Relation | Formula | Holds as | Evidence | Error | Valid for | Limited by |
|---|---|---|---|---|---|---|
| random walk of a gyroradius at the rate v_Ti/a | \(\chi_{gB}= \frac{2.828\,{M}^{0.5}\,{m_p}^{0.5}\,{T_i}^{1.5}}{\,{e}^{2}\,{B}^{2}\,a}\) | definition | definition | exact | rho_i with v_Ti = sqrt(2 T/m), other conventions differ by factors up to 3 | nothing: unit of the diffusivity |
| step of a gyroradius per gyration, over 32 | \(\chi_B= \frac{0.0625\,T_i}{\,e\,B}\) | definition | definition | exact |  | nothing: unit of the diffusivity |
| gyro-Bohm from Bohm diffusivity | \(\chi_{gB}= 32\,\chi_B\,\rho_*\) | definition | proven, common knowledge | exact |  | nothing: identity |
| gyro-Bohm transport with the global level of W7-X, W7-AS and ASDEX Upgrade | \(\chi= \frac{0.254\,\chi_{gB}\,{q}^{1.5}\,{a}^{0.5}}{\,{R}^{0.5}}\) | causal | empirical, [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a), [Bozhenkov 2020](https://doi.org/10.1088/1741-4326/ab7867) against | factor 2 | L-mode and electron-heated stellarators. Level converted from the fitted confinement time with chi = 3 a^2/(16 tau) for hydrogen, q^1.5 added ad hoc | theory: distance to the threshold is taken as constant. **Disagreement:** W7-X after pellets is about 5 times lower |
| critical gradient model | `chi = chi_s q^1.5 chi_gB (R/L_T - (R/L_T)_c) for R/L_T above the threshold, chi_s from 0.1 to 5` | causal | empirical, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Mantica 2009](https://doi.org/10.1103/physrevlett.102.175002), [Roach 2008](https://doi.org/10.1088/0029-5515/48/12/125001), [Citrin 2014](https://doi.org/10.1088/0029-5515/54/2/023008), [Beurskens 2021](https://doi.org/10.1088/1741-4326/ac1653) | factor 2 | local exponents at R/L_T = 1.3 times the threshold | inputs: distance to the threshold is smaller than the error of the gradient. **Disagreement:** chi_s differs by more than 10 between discharges with and without rotation |
| effective diffusivity from the confinement time | \(\chi= \frac{0.1875\,{a}^{2}}{\,\tau_E}\) | definition | derived, common knowledge | factor 2 | uniform heating, density and diffusivity in a cylinder, cold edge. A pedestal lowers the true value | theory: heating, density and diffusivity are not uniform |
| reduction of gyro-Bohm transport in small devices | `chi = chi_gB F(rho_*), F falls with rho_* and is constant for rho_* below 1/300` | causal | simulated, [Lin 2002](https://doi.org/10.1103/physrevlett.88.195004), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [McMillan 2010](https://doi.org/10.1103/physrevlett.105.155001) | factor 2 | \(\rho_*\) \(1.00\cdot10^{-3}\) to \(0.02\), exponent -0.5 at rho_* near 0.01 is a middle between Bohm -1 and gyro-Bohm 0 | numerics: few global runs at small rho_*, most with adiabatic electrons. **Disagreement:** the cause is the width of the gradient region and not the device size |
| heat pulse over power balance diffusivity | \(\chi^{HP}= \,\chi\,S_T\) | constraint | derived, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | 20 % | flux depends on the local gradient only | theory: coupling to density and the other species is left out |
| growth of ion temperature gradient modes above threshold | \(\gamma= \frac{0.19\,v_{Ti}}{\,R}\) | causal | simulated, [Dimits 2000](https://doi.org/10.1063/1.873896) | factor 2 | gradients of the Cyclone case, wavelength of a few gyroradii | inputs: distance to the threshold |
| linear threshold at flat density (tokamak) | `(R/L_Ti)_c = 4/3 (1 + T_i/T_e) (1 + 2 s/q)` | causal | derived, [Romanelli 1989](https://doi.org/10.1063/1.859023), [Dimits 2000](https://doi.org/10.1063/1.873896), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | factor 2 | R/L_n below 2, exponents at T_i = T_e, s = 1, q = 2 | theory: circular surfaces, adiabatic electrons, no zonal flows. **Disagreement:** zonal flows raise the effective threshold from about 4 to 6 in the Cyclone case |
| threshold of trapped electron modes (tokamak) | `(R/L_Te)_c = (0.357 e^0.5 + 0.271)/e^0.5 (4.90 - 1.31 R/L_n + 2.68 s + ln(1 + 20 nu_eff)), e = r/R` | causal | simulated, [Peeters 2005](https://doi.org/10.1063/1.1848111), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | factor 2 | 1 < R/L_n < 3, electron heating, exponents at s = 1, R/L_n = 2, e = 0.17, nu_eff = 0 | inputs: density gradient and collisionality |
| threshold of electron temperature gradient modes (tokamak) | `(R/L_Te)_c = (1 + Z_eff T_e/T_i) (1.33 + 1.91 s/q) (1 - 1.5 e), at least 0.8 R/L_n` | causal | simulated, [Jenko 2001](https://doi.org/10.1063/1.1391261) | 20 % | circular surfaces, exponents at Z_eff = 1.5, T_e = T_i, s/q = 0.5 | theory: linear threshold, coupling to ion scales left out |
| zonal flow left in a tokamak (tokamak) | `1/(1 + 1.6 q^2/e^0.5), e = r/R` | causal | derived, [source](https://doi.org/10.48550/arxiv.1505.03000), [Rosenbluth 1998](https://doi.org/10.1103/physrevlett.80.724) | 20 % | exponents at q = 2, e = 0.17 | theory: large aspect ratio, long waves, no collisions |
| zonal flow left in a stellarator (stellarator) | `orbit averages in the full field, no closed formula. Trapped particles that drift radially lower it` | causal | simulated, [Monreal 2016](https://doi.org/10.48550/arXiv.1505.03000) | 20 % |  | experiment: no measured residual. **Disagreement:** adiabatic electrons give a wrong value even at long wavelength |
| sensitivity of the flux near the threshold | `(2 g - g_c)/(g - g_c), g = R/L_T, g_c its threshold` | causal | derived, [Holland 2013](https://doi.org/10.1088/0029-5515/53/8/083027), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Mantica 2011](https://doi.org/10.1103/physrevlett.107.135004) | factor 2 | flux K g (g - g_c), exponents at g = 1.3 g_c, where the value is 5.3 | inputs: threshold and gradient |
| shearing rate from the radial electric field | \(\gamma_E= \frac{\,E_r}{\,B\,a}\) | definition | derived, common knowledge | factor 2 | E_r varies on the length a. Narrow layers shear faster by a over their width | experiment: second derivative of a measured profile |
| shear of the diamagnetic electric field | \(\gamma_E= \frac{0.5\,v_{Ti}\,\rho_*}{\,a}\) | causal | derived, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | factor 2 | E_r = T/(e a) | theory: plasma without rotation, gradient length a. **Disagreement:** driven rotation of present tokamaks is faster and does not scale with rho_* |
| linear quench rule (tokamak) | \(\gamma_{net}= \gamma-0.5\,\gamma_E\) | causal | simulated, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Terry 2000](https://doi.org/10.1103/RevModPhys.72.109), [Citrin 2013](https://doi.org/10.1103/physrevlett.111.155001) | 20 % | flow without parallel shear drive. Coefficients from 0.5 to 0.75 in use | theory: parallel flow shear drives its own instability. **Disagreement:** with parallel shear at high q no level of flow shear quenches the transport |
| gyroradius over gradient length (tokamak) | \(\rho_T^*= \frac{0.707\,\rho_*\,R/L_T}{\,A}\) | definition | definition, common knowledge, [JET barriers 2003](https://doi.org/10.1088/0741-3335/45/6/307) | exact | rho_s = rho_i/sqrt(2) at T_e = T_i. A barrier is counted above 0.014 in JET | nothing: definition |
| power through the plasma surface | \(q_h= \frac{\,P}{\,S}\) | constraint | derived, [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001) | 5 % | steady state without core radiation | inputs: absorbed power, radiation and exchange between species |
| definition of the effective diffusivity | \(q_h= \frac{\,n\,\chi\,T_i\,R/L_T}{\,R}\) | definition | definition | exact | one species. Convection and off-diagonal fluxes are hidden in chi | nothing: definition |
| temperature with the gradient held at its threshold | \(T_i\propto \frac{\,{P}^{0.4}\,{B}^{0.8}\,{a}^{0.4}}{\,{n}^{0.4}\,{R}^{0.4}\,{M}^{0.2}}\) | causal | derived, common knowledge, [Beurskens 2021](https://doi.org/10.1088/1741-4326/ac1653) against | factor 2 | gyro-Bohm heat flux at fixed gradient | theory: threshold and stiffness taken as constant. **Disagreement:** W7-X with electron heating shows no rise of T_i |
| central ion temperature of electron-heated W7-X plasmas (stellarator) | \(T_i= 1.5\) | correlation | empirical, [Beurskens 2021](https://doi.org/10.1088/1741-4326/ac1653), [Banon Navarro 2023](https://doi.org/10.1088/1741-4326/acc3af), [Bozhenkov 2020](https://doi.org/10.1088/1741-4326/ab7867) against, [Carralero 2021](https://doi.org/10.1088/1741-4326/ac112f) | 20 % | \(P\) \(1\) to \(7\), \(n\) \(1.00\cdot10^{18}\) to \(1.50\cdot10^{20}\), gas fuelling, electron cyclotron heating | theory: weak exchange and T_e/T_i lower the threshold. **Disagreement:** above 3 keV after pellets with 5 MW |
| peaking set by the gradient | `exp(g d/R), g = mean R/L_T, d = distance of the two radii` | constraint | derived, common knowledge | 5 % | exponents at g = 6, d = 0.65 a, A = 3 | inputs: gradient near the axis and edge temperature |
| stored energy in steady state | \(W= \,P\,\tau_E\) | definition | definition | exact |  | nothing: definition of the confinement time |
| measured confinement time | \(\tau_E= \frac{\,W}{\,P}\) | definition | definition | exact | steady state. Power enters the measured time, so its error correlates with the regressor | nothing: definition |
| mean beta from the stored energy | \(\beta= \frac{1.333\,\mu_0\,W}{\,{B}^{2}\,V}\) | constraint | proven, common knowledge | exact |  | nothing: isotropic pressure |
| mean temperature from the stored energy | \(T_i= \frac{0.3333\,W}{\,n\,V}\) | constraint | derived, common knowledge | 5 % | T_i = T_e, pure hydrogen plasma, thermal energy | inputs: dilution and unequal temperatures |
| electrons as hot as the ions | \(T_e= \,T_i\) | correlation | assumed, common knowledge | 20 % | energy exchange faster than transport, dense plasma | inputs: share of the heating that goes to the electrons. **Disagreement:** T_e above T_i by a factor of up to 3 with electron heating at low density |
| triple product from power and confinement | \(nT\tau_E= \frac{0.3333\,P\,{\tau_E}^{2}}{\,V}\) | constraint | proven, common knowledge | 5 % | n T tau with W = 3 n T V | inputs: profiles and dilution |
| momentum follows heat (tokamak) | \(\chi_\phi= \,Pr\,\chi\) | definition | definition | exact |  | nothing: definition of the Prandtl number |
| Prandtl number, independent of the plasma parameters (tokamak) | \(Pr= 1\) | correlation | empirical, [Tala 2011](https://doi.org/10.1088/0029-5515/51/12/123002), [Ida 2014](https://doi.org/10.1088/0029-5515/54/4/045001) | 20 % |  | experiment: separation of diffusion, pinch and residual stress. **Disagreement:** 0.18 to 0.35 in JET when the pinch is left out |
| pinch number of momentum (tokamak) | `1.2 R/L_n + 1.4` | causal | empirical, [Tala 2011](https://doi.org/10.1088/0029-5515/51/12/123002), [Weisen 2012](https://doi.org/10.1088/0029-5515/52/4/042001), [Peeters 2007](https://doi.org/10.1103/physrevlett.98.265003) | 20 % | exponent at R/L_n = 2 | experiment: one device, residual stress not separated. **Disagreement:** gyrokinetic dependence on R/L_n is weaker |
| particle diffusivity as a fraction of the heat diffusivity | \(D= 0.5\,\chi\) | correlation | assumed, common knowledge | factor 2 | ratios from 0.2 to 1 in use | experiment: flux of neutrals is not measured well |
| density gradient without core source | \(R/L_n= \,-RV/D\) | constraint | proven, common knowledge | 5 % | no particle source inside the surface, steady state | inputs: beam source and Ware pinch |
| density peaking against collisionality (tokamak) | `1.35 - 0.12 ln(nu_eff) - 4 beta + 1.3 G, G = beam source over diffusion` | correlation | empirical, [Angioni 2007](https://doi.org/10.1088/0029-5515/47/9/033), [Greenwald 2007](https://doi.org/10.1088/0029-5515/47/9/l03) | 5 % | ELMy H-mode, nu_eff = collision over curvature drift frequency, exponents at peaking 1.35 and beta 2 % | theory: cause of the pinch at high collisionality. **Disagreement:** the density limit fraction fits equally well without C-Mod data |
| particle over energy confinement time | \(\tau_p= 3\,\tau_E\) | correlation | assumed, common knowledge | factor 10 | with recycling the effective time is 5 to 10 energy confinement times | experiment: recycling and fuelling efficiency |
| turbulent impurity diffusivity follows heat | \(D_Z= \,\chi\) | correlation | assumed, [Geiger 2019](https://doi.org/10.1088/1741-4326/aaff71), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | factor 2 | outside barriers and the core without turbulence, where neoclassical convection of heavy ions rules | experiment: impurity sources |
| ion gyrofrequency | \(\omega_{ci}= \frac{\,e\,B}{\,M\,m_p}\) | definition | definition | exact |  | nothing: definition |
| definition | \(\omega_{ci}\tau_E= \,\tau_E\,\omega_{ci}\) | definition | definition | exact |  | nothing: definition |
| similarity of the confinement time | `omega_ci tau_E = F(rho_*, beta, nu_*, q, geometry, M, T_e/T_i, Mach number)` | constraint | proven, [Connor 1977](https://doi.org/10.1088/0029-5515/17/5/015), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | 5 % | transport from the kinetic equation with Maxwell equations, long wavelength against the Debye length. Exponents are the middle of scans and fits | theory: quantities outside rho_*, beta, nu_* such as neutrals, radiation and the wall. **Disagreement:** matching the density limit fraction in place of nu_* fails |
| gyro-Bohm transport | \(\omega_{ci}\tau_E\propto \frac{1}{\,{\rho_*}^{3}}\) | causal | derived, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Yamada 2019](https://doi.org/10.1103/physrevlett.123.185001) | factor 2 |  | theory: local transport, small rho_* |
| Bohm transport | \(\omega_{ci}\tau_E\propto \frac{1}{\,{\rho_*}^{2}}\) | causal | derived, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | factor 2 |  | theory: eddies of the size of the plasma |
| IPB98(y,2) in dimensionless variables (tokamak) | \(\omega_{ci}\tau_E\propto \frac{\,{M}^{0.96}}{\,{\rho_*}^{2.694}\,{\beta}^{0.895}\,{\nu_*}^{8.00\cdot10^{-3}}\,{q}^{3}}\) | correlation | derived, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91), [Petty 1998](https://doi.org/10.1088/0029-5515/38/8/306) against, [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001) against | factor 2 |  | experiment: beta, nu_* and q collinear in the database. **Disagreement:** dedicated scans show no loss with beta in JET and DIII-D and a loss with collisionality |
| ITPA20 in dimensionless variables (tokamak) | \(\omega_{ci}\tau_E\propto \frac{1}{\,{\rho_*}^{2.325}\,{\beta}^{1.15}\,{\nu_*}^{0.146}\,{q}^{2.96}}\) | correlation | derived, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | factor 2 |  | experiment: collinear inputs, the conversion multiplies the errors. **Disagreement:** a fit of the ITER-like subset in dimensionless variables gives beta 0.12 +- 0.22 |
| Bayesian fit in dimensionless variables (tokamak) | \(\omega_{ci}\tau_E\propto \frac{\,{\beta}^{0.12}\,{1+\delta}^{0.14}\,{\kappa}^{1.89}\,{M}^{0.62}}{\,{\rho_*}^{1.97}\,{\nu_*}^{0.426}\,{q}^{1.03}}\) | correlation | empirical, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | factor 2 | ELMy H-mode, ITER-like subset, scatter 0.31 in ln tau | experiment: hidden variables such as rotation and heating mix |
| beta scans in JET and DIII-D (tokamak) | \(\omega_{ci}\tau_E\propto 1\) | causal | empirical, [McDonald 2004](https://doi.org/10.1088/0741-3335/46/5A/023), [Petty 1998](https://doi.org/10.1088/0029-5515/38/8/306) | 20 % | ELMy H-mode at fixed rho_*, nu_*, q, low triangularity, beta_N 0.7 to 2 | experiment: pedestal and shape change with beta. **Disagreement:** ASDEX Upgrade -0.9, JT-60U -0.6 to -0.7 |
| beta scans in ASDEX Upgrade and JT-60U (tokamak) | \(\omega_{ci}\tau_E\propto \frac{1}{\,{\beta}^{0.8}}\) | causal | empirical, [Vermare 2007](https://doi.org/10.1088/0029-5515/47/5/014), [Urano 2006](https://doi.org/10.1088/0029-5515/46/8/003), [Takizuka 2006](https://doi.org/10.1088/0741-3335/48/6/007) | 20 % | ELMy H-mode at fixed rho_*, nu_*, q, beta_N 1.4 to 2.2 in ASDEX Upgrade | theory: microtearing modes, pedestal and fuelling are candidates. **Disagreement:** JET and DIII-D show no dependence |
| collisionality scans (tokamak) | \(\omega_{ci}\tau_E\propto \frac{1}{\,{\nu_*}^{0.35}}\) | causal | empirical, common knowledge, [Kaye 2007](https://doi.org/10.1088/0029-5515/47/7/001), [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001) | 20 % | H-mode at fixed rho_*, beta, q. NSTX steeper | experiment: few scans, exponent differs between devices. **Disagreement:** IPB98(y,2) has -0.01 |
| ISS04 in dimensionless variables (stellarator) | \(\omega_{ci}\tau_E\propto \frac{\,{\iota}^{1.051}}{\,{\rho_*}^{2.808}\,{\beta}^{0.173}\,{\nu_*}^{6.00\cdot10^{-3}}}\) | correlation | derived, [Dinklage 2007](https://doi.org/10.13182/FST07-A1281), [Yamada 2019](https://doi.org/10.1103/physrevlett.123.185001) | factor 2 |  | inputs: factor per configuration was fitted first. **Disagreement:** a subset of W7-AS prefers the collisional model without beta |
| gyro-Bohm transport in engineering variables | \(\tau_E= \frac{3.54\cdot10^{-13}\,{a}^{2.2}\,{R}^{0.8}\,{n}^{0.6}\,{B}^{0.8}}{\,{P}^{0.6}\,{q}^{0.6}\,{M}^{0.2}}\) | causal | derived, [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a), [Weisen 2020](https://doi.org/10.1017/s0022377820000781) against | factor 2 | gradient length sqrt(a R), a from the plasma cross section. Prefactor fitted to hydrogen plasmas | theory: fixed distance to the threshold, no pedestal. **Disagreement:** measured dependence on ion mass has the opposite sign |
| Bohm transport in engineering variables | \(\tau_E\propto \frac{\,{a}^{2}\,{R}^{0.5}\,{n}^{0.5}\,{B}^{0.5}}{\,{P}^{0.5}}\) | causal | derived, common knowledge | factor 2 |  | theory: no mechanism for the step size |
| L-mode against field from quasilinear transport (tokamak) | \(\tau_E\propto \,{B}^{0.1}\) | causal | simulated, [Angioni 2023](https://doi.org/10.1088/1741-4326/acc193) | 5 % | fixed current and size, 0.07 with ion and 0.26 with electron heating | theory: edge of the L-mode, saturation rule |
| L-mode against size from quasilinear transport (tokamak) | \(\tau_E\propto \,{R}^{2.77}\) | causal | simulated, [Angioni 2023](https://doi.org/10.1088/1741-4326/acc193) | unknown | current scaled with the size. 2.55 to 2.59 at other choices | experiment: no test at reactor size. **Disagreement:** ITER89-P has 1.5 and the L-mode IPB98 law 1.83 |
| IPB98(y,2), ELMy H-mode (tokamak) | \(\tau_E= \frac{9.11\cdot10^{-10}\,{I_p}^{0.93}\,{B}^{0.15}\,{n}^{0.41}\,{R}^{1.97}\,{\kappa}^{0.78}\,{M}^{0.19}}{\,{P}^{0.69}\,{A}^{0.58}}\) | correlation | empirical, [ITER Physics Basis 1999](https://doi.org/10.1088/0029-5515/39/12/302), [Luda 2021](https://doi.org/10.1088/1741-4326/ac3293), [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001), [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02), [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | 20 % | \(R\) \(0.28\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(n\) \(1.20\cdot10^{19}\) to \(4.30\cdot10^{20}\), thermal energy, absorbed power less lost fast ions and dW/dt with radiation not subtracted, elongation V/(2 pi^2 a^2 R) | experiment: hidden variables, collinear inputs. **Disagreement:** overpredicts near the density limit in metallic devices, beta -0.9 against none in JET and DIII-D scans |
| ITPA20, ELMy H-mode (tokamak) | \(\tau_E= \frac{1.46\cdot10^{-6}\,{I_p}^{0.98}\,{B}^{0.22}\,{n}^{0.24}\,{R}^{1.71}\,{1+\delta}^{0.36}\,{\kappa}^{0.8}\,{M}^{0.2}}{\,{P}^{0.669}\,{A}^{0.35}}\) | correlation | empirical, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | 20 % | \(R\) \(0.28\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), exponents must not be varied one at a time | experiment: two near collinearities among current, field, size and aspect ratio. **Disagreement:** same data as IPB98(y,2) in large part |
| ITPA20-IL, ITER-like subset (tokamak) | \(\tau_E= \frac{1.08\cdot10^{-4}\,{I_p}^{1.29}\,{n}^{0.147}\,{R}^{1.19}\,{1+\delta}^{0.56}\,{\kappa}^{0.67}\,{M}^{0.3}}{\,{B}^{0.13}\,{P}^{0.644}}\) | correlation | empirical, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | 20 % | \(\kappa\) \(1.3\) to \(2.2\), \(A\) \(2\) to \(6.5\), q95 above 2.8, effective charge below 5. Prefactor 0.035 to 0.126 within one standard deviation | experiment: few devices of similar shape. **Disagreement:** metal and carbon walls differ, size exponent 0.67 against 1.40 |
| regression with a level and trends per device (tokamak) | \(\tau_E= \frac{9.14\cdot10^{-8}\,I_p\,{B}^{0.22}\,{n}^{0.3}\,{R}^{1.87}\,{1+\delta}^{0.6}\,{\kappa}^{0.47}\,{M}^{0.37}}{\,{P}^{0.68}\,{A}^{0.42}}\) | correlation | empirical, [Verdoolaege 2021](https://doi.org/10.1088/1741-4326/abdb91) | factor 1.23, measured | ELMy H-mode. Level from the printed prediction for ITER, rounded | experiment: differences between devices are not explained by the inputs. **Disagreement:** ITER 4.1 s against 3.07 s of ITPA20 from the same data |
| H-mode with errors in all variables (tokamak) | \(\tau_E= \frac{1.24\cdot10^{-8}\,{I_p}^{0.75}\,{B}^{0.32}\,{n}^{0.35}\,{R}^{2}\,{\kappa}^{1.14}\,{M}^{0.06}}{\,{P}^{0.62}\,{A}^{0.76}}\) | correlation | empirical, [McDonald 2007](https://doi.org/10.1088/0029-5515/47/3/001) | 20 % | standard data of database 3 | inputs: quoted measurement errors are estimates of the teams |
| H-mode constrained to electrostatic gyro-Bohm transport (tokamak) | \(\tau_E= \frac{1.37\cdot10^{-11}\,{I_p}^{0.83}\,{B}^{0.07}\,{n}^{0.49}\,{R}^{1.81}\,{a}^{0.3}\,{\kappa}^{0.75}\,{M}^{0.14}}{\,{P}^{0.55}}\) | correlation | empirical, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | 20 % | exponent of the elongation 0.75. The review prints 1.75, which misses its own ITER value by 1.75 | theory: absence of a beta dependence is imposed. **Disagreement:** ASDEX Upgrade and JT-60U lose confinement with beta |
| H-mode constrained to transport without beta (tokamak) | \(\tau_E= \frac{9.94\cdot10^{-12}\,{I_p}^{0.72}\,{B}^{0.09}\,{n}^{0.51}\,{R}^{2.14}\,{\kappa}^{0.74}\,{M}^{0.1}}{\,{P}^{0.55}\,{A}^{0.78}}\) | correlation | empirical, [Doyle 2007](https://doi.org/10.1088/0029-5515/47/6/S02) | 20 % |  | theory: absence of a beta dependence is imposed. **Disagreement:** ASDEX Upgrade and JT-60U lose confinement with beta |
| ITER89-P, L-mode, total energy (tokamak) | \(\tau_E= \frac{4.80\cdot10^{-4}\,{I_p}^{0.85}\,{B}^{0.2}\,{n}^{0.1}\,{R}^{1.5}\,{\kappa}^{0.5}\,{M}^{0.5}}{\,{P}^{0.5}\,{A}^{0.3}}\) | correlation | empirical, [Yushmanov 1990](https://doi.org/10.1088/0029-5515/30/10/001), [Dose 1996](https://doi.org/10.1088/0029-5515/36/6/I05) | 20 % | L-mode with auxiliary heating, a and R enter as R^1.2 a^0.3 | experiment: fast ions included in the energy. **Disagreement:** W7-AS data prefer the Lackner-Gottardi law by 37 dB |
| L-mode, thermal energy, 1997 (tokamak) | \(\tau_E= \frac{5.78\cdot10^{-10}\,{I_p}^{0.96}\,{B}^{0.03}\,{n}^{0.4}\,{R}^{1.83}\,{\kappa}^{0.64}\,{A}^{0.06}\,{M}^{0.2}}{\,{P}^{0.73}}\) | correlation | empirical, [Kaye 1997](https://doi.org/10.1088/0029-5515/37/9/i10) | 20 % | L-mode | experiment: hidden variables |
| Goldston law, auxiliary heating (tokamak) | \(\tau_E= \frac{0.037\,I_p\,{R}^{1.75}\,{\kappa}^{0.5}}{\,{P}^{0.5}\,{a}^{0.37}}\) | correlation | empirical, [Goldston 1984](https://doi.org/10.1088/0741-3335/26/1A/308) | factor 2 | L-mode with deuterium as target plasma, no ohmic part | experiment: small devices of 1984. **Disagreement:** violates the similarity constraint, 6.0 in place of 5 |
| isotope experiments in JET H-mode (tokamak) | \(\tau_E\propto \,{M}^{0.5}\) | causal | empirical, [Weisen 2020](https://doi.org/10.1017/s0022377820000781), [Belli 2020](https://doi.org/10.1103/physrevlett.125.015001), [Howard 2025](https://doi.org/10.1088/1741-4326/ad8804) | 20 % | ELMy H-mode in hydrogen and deuterium | theory: part of core, collisions and pedestal. **Disagreement:** LHD shows none, gyro-Bohm gives -0.2 at fixed power |
| H-mode from similarity experiments (tokamak) | \(\tau_E= \frac{4.33\cdot10^{-8}\,{I_p}^{0.75}\,{B}^{0.3}\,{n}^{0.32}\,{R}^{2.09}\,{\kappa}^{0.88}}{\,{P}^{0.47}\,{A}^{0.84}}\) | correlation | empirical, [Menard 2019](https://doi.org/10.1098/rsta.2017.0440) | 20 % | \(A\) \(1.3\) to \(6.3\), ELMy H-mode | theory: no beta dependence is imposed. **Disagreement:** ASDEX Upgrade and JT-60U lose confinement with beta |
| H-mode, core and pedestal (tokamak) | \(\tau_E= \tau_{core}+\tau_{ped}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | exact | exact sum, the errors are those of its terms. Use core and pedestal laws fitted together | experiment: 7 devices with measured pedestals. **Disagreement:** one power law fits the sum as well, 15.8 against 15.2 % |
| pedestal energy over power, heat conduction in the barrier (tokamak) | \(\tau_{ped}= \frac{5.95\cdot10^{-5}\,{I_p}^{1.57}\,{B}^{0.24}\,{n}^{0.05}\,{R}^{1.41}\,{\kappa}^{1.74}\,{A}^{2.13}\,{M}^{0.2}\,{F_q}^{2.46}}{\,{P}^{0.84}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | factor 1.26, measured | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), ELMy H-mode. The exponent 2.13 of the aspect ratio rests on few devices | experiment: pedestal profiles of few devices |
| pedestal energy over power without type III modes (tokamak) | \(\tau_{ped}= \frac{0.0168\,{I_p}^{1.4}\,{B}^{0.56}\,{R}^{1.69}\,{\kappa}^{0.88}\,{M}^{0.2}\,{F_q}^{2.09}}{\,{n}^{0.02}\,{P}^{0.77}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | factor 1.21, measured | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), H-mode without type III edge localised modes | experiment: pedestal profiles of few devices |
| pedestal energy over power at the stability limit (tokamak) | \(\tau_{ped}= \frac{1501.891\,{I_p}^{2}\,{R}^{0.5309}\,{A}^{0.4691}\,{M}^{0.4815}\,{F_q}^{1.519}}{\,{n}^{0.2346}\,P\,{\kappa}^{0.2346}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | factor 1.34, measured | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), pedestal at the ballooning limit. The mass stands in the gyroradius, as the printed energies of ITER and FIRE require | experiment: pedestal profiles of few devices |
| core energy over power, pedestal without type III modes (tokamak) | \(\tau_{core}= \frac{1.95\cdot10^{-9}\,{I_p}^{0.88}\,{B}^{0.16}\,{n}^{0.41}\,{R}^{1.92}\,{\kappa}^{0.49}\,{M}^{0.2}}{\,{P}^{0.74}\,{A}^{1.36}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | factor 1.19, measured | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), ELMy H-mode | experiment: pedestal profiles of few devices |
| core energy over power, heat conduction in the barrier (tokamak) | \(\tau_{core}= \frac{2.00\cdot10^{-10}\,{I_p}^{0.87}\,{B}^{0.04}\,{n}^{0.46}\,{R}^{1.94}\,{\kappa}^{0.13}\,{M}^{0.25}}{\,{P}^{0.67}\,{A}^{1.24}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | 20 % | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), ELMy H-mode | experiment: pedestal profiles of few devices |
| core energy over power, pedestal at the stability limit (tokamak) | \(\tau_{core}= \frac{1.55\cdot10^{-15}\,{I_p}^{0.53}\,{B}^{0.13}\,{n}^{0.69}\,{R}^{2.51}\,{\kappa}^{0.86}\,{M}^{0.18}}{\,{P}^{0.55}\,{A}^{0.9}}\) | correlation | empirical, [Cordey 2003](https://doi.org/10.1088/0029-5515/43/8/305) | 20 % | \(R\) \(0.56\) to \(3.4\), \(I_p\) \(0.16\) to \(5.1\), \(P\) \(0.15\) to \(24.7\), \(A\) \(2.4\) to \(6.3\), ELMy H-mode | experiment: pedestal profiles of few devices |
| edge safety factor over the cylindrical one (tokamak) | \(F_q= \frac{0.2\,q\,R\,I_p}{\,\kappa\,{a}^{2}\,B}\) | definition | definition | exact | safety factor at 95 % of the flux, elongation from the area | nothing: definition |
| H-mode of NSTX, least squares (tokamak) | \(\tau_E= \frac{5.14\cdot10^{-10}\,{I_p}^{0.57}\,{B}^{1.08}\,{n}^{0.44}}{\,{P}^{0.73}}\) | correlation | empirical, [Kaye 2006](https://doi.org/10.1088/0029-5515/46/10/002) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.5\), \(R\) \(0.82\) to \(0.93\), size and shape of NSTX | experiment: one size, power and density collinear. **Disagreement:** current dominates over the field at usual aspect ratio |
| ELMy H-mode of NSTX, least squares (tokamak) | \(\tau_E= \frac{7.18\cdot10^{-10}\,{I_p}^{0.58}\,{B}^{1.01}\,{n}^{0.43}}{\,{P}^{0.7}}\) | correlation | empirical, [Kaye 2006](https://doi.org/10.1088/0029-5515/46/10/002) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.5\), \(R\) \(0.82\) to \(0.93\), size and shape of NSTX | experiment: one size, power and density collinear. **Disagreement:** current dominates over the field at usual aspect ratio |
| H-mode of NSTX with errors in the variables (tokamak) | \(\tau_E= \frac{6.74\cdot10^{-7}\,{I_p}^{0.52}\,{B}^{0.87}\,{n}^{0.27}}{\,{P}^{0.5}}\) | correlation | empirical, [Kaye 2006](https://doi.org/10.1088/0029-5515/46/10/002) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.5\), \(R\) \(0.82\) to \(0.93\), size and shape of NSTX | experiment: one size, power and density collinear. **Disagreement:** current dominates over the field at usual aspect ratio |
| H-mode of NSTX with errors in the variables, no density (tokamak) | \(\tau_E= \frac{0.1313\,{I_p}^{0.56}\,{B}^{0.94}}{\,{P}^{0.4}}\) | correlation | empirical, [Kaye 2006](https://doi.org/10.1088/0029-5515/46/10/002), [Buxton 2019](https://doi.org/10.1088/1361-6587/aaf7e5) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.5\), \(R\) \(0.82\) to \(0.93\), size and shape of NSTX | experiment: one size, power and density collinear. **Disagreement:** current dominates over the field at usual aspect ratio |
| H-mode of spherical tokamaks, gyro-Bohm size scaling (tokamak) | \(\tau_E= \frac{1.872\,{I_p}^{0.54}\,{B}^{0.91}\,{R}^{2.14}}{\,{n}^{0.05}\,{P}^{0.38}}\) | correlation | empirical, [Buxton 2019](https://doi.org/10.1088/1361-6587/aaf7e5) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.5\), \(R\) \(0.3\) to \(0.93\), shape of NSTX, size exponent from similarity with gyro-Bohm transport | theory: size exponent is assumed, not measured |
| NSTX law with the geometry of IPB98(y,2) (tokamak) | \(\tau_E= \frac{4.15\cdot10^{-10}\,{I_p}^{0.57}\,{B}^{1.08}\,{n}^{0.44}\,{R}^{1.97}\,{\kappa}^{0.78}\,{M}^{0.19}}{\,{P}^{0.73}\,{A}^{0.58}}\) | correlation | empirical, [Menard 2019](https://doi.org/10.1098/rsta.2017.0440) | 20 % | \(I_p\) \(0.6\) to \(1.2\), \(B\) \(0.3\) to \(0.45\), \(n\) \(1.50\cdot10^{19}\) to \(7.00\cdot10^{19}\), \(P\) \(1.5\) to \(7\), \(A\) \(1.25\) to \(1.7\), aspect ratio below 1.7. Size, shape and mass not fitted | experiment: one size |
| H-mode of MAST (tokamak) | \(\tau_E= \frac{0.186\,{I_p}^{0.59}\,{B}^{1.4}}{\,{P}^{0.73}}\) | correlation | empirical, [Valovic 2009](https://doi.org/10.1088/0029-5515/49/7/075016), [Buxton 2019](https://doi.org/10.1088/1361-6587/aaf7e5) | 20 % | \(I_p\) \(0.6\) to \(1.17\), \(B\) \(0.34\) to \(0.5\), \(P\) \(1\) to \(4\), \(A\) \(1.3\) to \(1.6\), \(R\) \(0.77\) to \(0.9\), size and shape of MAST | experiment: one size, energy and field collinear. **Disagreement:** field exponent 1.4 against 0.15 at usual aspect ratio |
| H-mode of Globus-M2 (tokamak) | \(\tau_E= \frac{2.95\cdot10^{-14}\,{I_p}^{0.53}\,{B}^{1.05}\,{n}^{0.65}\,{R}^{2.66}\,{\kappa}^{0.78}}{\,{P}^{0.58}}\) | correlation | empirical, [Kurskiev 2021](https://doi.org/10.1088/1741-4326/ac38c9) | 20 % | \(I_p\) \(0.2\) to \(0.4\), \(B\) \(0.4\) to \(0.8\), \(A\) \(1.4\) to \(1.7\), size exponent from similarity | experiment: one size. **Disagreement:** 9 to 10 times the confinement time assumed for STEP |
| I-mode of Alcator C-Mod (tokamak) | \(\tau_E= \frac{5.57\cdot10^{-3}\,{I_p}^{0.68}\,{B}^{0.77}\,{n}^{0.02}}{\,{P}^{0.29}}\) | correlation | empirical, [Hubbard 2017](https://doi.org/10.1088/1741-4326/aa8570) | 20 % | \(I_p\) \(0.55\) to \(1.7\), \(B\) \(2.8\) to \(8\), \(P\) \(1\) to \(6\), \(R\) \(0.66\) to \(0.7\), size and shape of Alcator C-Mod | experiment: one size. **Disagreement:** scans of the same device give density^0.41 at fixed current and current^0.37 at fixed density |
| I-mode of EAST (tokamak) | \(\tau_E= \frac{3.37\cdot10^{-3}\,{I_p}^{0.51}\,{n}^{0.08}}{\,{P}^{0.53}}\) | correlation | empirical, [Zhong 2026](https://arxiv.org/abs/2607.13390) | 20 % | \(I_p\) \(0.4\) to \(0.6\), \(n\) \(1.80\cdot10^{19}\) to \(6.00\cdot10^{19}\), \(P\) \(1\) to \(3\), \(B\) \(2.4\) to \(2.55\), \(R\) \(1.8\) to \(1.95\), field 2.47 T, size and shape of EAST | experiment: one size and field. **Disagreement:** power degradation -0.53 against -0.29 in Alcator C-Mod |
| negative triangularity of DIII-D (tokamak) | \(\tau_E= \frac{1.68\cdot10^{-11}\,{I_p}^{1.02}\,{B}^{0.11}\,{n}^{0.51}\,{R}^{1.97}\,{\kappa}^{0.78}\,{M}^{0.19}}{\,{P}^{0.91}\,{A}^{0.58}}\) | correlation | empirical, [Lunia 2025](https://arxiv.org/abs/2509.04279) | 20 % | \(I_p\) \(0.5\) to \(1.2\), \(B\) \(1\) to \(2.2\), \(n\) \(1.50\cdot10^{19}\) to \(1.00\cdot10^{20}\), \(P\) \(1\) to \(15\), \(R\) \(1.6\) to \(1.8\), triangularity about -0.5, size and shape of DIII-D. Exponents of size, shape and mass are those of IPB98(y,2), not fitted | experiment: one size. **Disagreement:** power degradation -0.91 against -0.69 in H-mode |
| linear ohmic confinement (tokamak) | \(\tau_E= 7.00\cdot10^{-22}\,n\,q\,{R}^{2}\,a\,{\kappa}^{0.5}\) | correlation | empirical, [Rice 2020](https://doi.org/10.1088/1741-4326/abac4b) | 20 % | \(R\) \(0.5\) to \(3\), \(B\) \(0.8\) to \(8\), \(n\) \(1.00\cdot10^{18}\) to \(2.00\cdot10^{20}\), ohmic heating below the density of saturation. Cylindrical safety factor in limited, q95 in diverted plasmas | experiment: small and medium devices. **Disagreement:** Alcator C-Mod rises slightly faster with the density |
| saturated ohmic confinement (tokamak) | \(\tau_E= \frac{4.80\cdot10^{-4}\,{I_p}^{0.85}\,{B}^{0.2}\,{n}^{0.1}\,{R}^{1.5}\,{\kappa}^{0.5}\,{M}^{0.5}}{\,{P}^{0.5}\,{A}^{0.3}}\) | correlation | empirical, [Rice 2020](https://doi.org/10.1088/1741-4326/abac4b) | 20 % | \(R\) \(0.5\) to \(3\), \(B\) \(0.8\) to \(8\), ohmic heating above the density of saturation, the L-mode law ITER89-P at the ohmic power | experiment: no separate regression |
| confinement relative to IPB98(y,2) (tokamak) | \(H_{98}= \frac{1.10\cdot10^{9}\,\tau_E\,{P}^{0.69}\,{A}^{0.58}}{\,{I_p}^{0.93}\,{B}^{0.15}\,{n}^{0.41}\,{R}^{1.97}\,{\kappa}^{0.78}\,{M}^{0.19}}\) | definition | definition | exact | 1 +- 0.2 in the database. L-mode about 0.5, hybrid scenarios 1.2 to 1.5 | nothing: definition |
| ISS95 (stellarator) | \(\tau_E= \frac{1.61\cdot10^{-11}\,{a}^{2.21}\,{R}^{0.65}\,{n}^{0.51}\,{B}^{0.83}\,{\iota}^{0.4}}{\,{P}^{0.59}}\) | correlation | empirical, [Dinklage 2007](https://doi.org/10.13182/FST07-A1281), [Stroth 1996](https://doi.org/10.1088/0029-5515/36/8/I11), [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a) | factor 1.49, measured | \(a\) \(0.09\) to \(0.6\), \(R\) \(0.9\) to \(5.5\), L-mode, transform at 2/3 of the radius. 0.105 replaces 0.079 for W7-AS. Error for a device outside of the fit | experiment: differences between configurations are not explained by the inputs |
| ISS04 (stellarator) | \(\tau_E= \frac{7.36\cdot10^{-12}\,{a}^{2.28}\,{R}^{0.64}\,{n}^{0.54}\,{B}^{0.84}\,{\iota}^{0.41}}{\,{P}^{0.61}}\) | correlation | empirical, [Dinklage 2007](https://doi.org/10.13182/FST07-A1281), [Fuchert 2020](https://doi.org/10.1088/1741-4326/ab6d40), [Bozhenkov 2020](https://doi.org/10.1088/1741-4326/ab7867) against, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb), [Yamada 2004](https://www.osti.gov/etdeweb/servlets/purl/20633172), [Bannmann 2026](https://doi.org/10.1103/q59k-8m26) | 20 % | \(a\) \(0.1\) to \(0.6\), \(R\) \(0.6\) to \(5.5\), known configuration factor, 1 for W7-AS, 0.3 to 1 for others | inputs: factor per configuration is fitted to the same data. **Disagreement:** error 0.24 without the factors against 0.027 with them |
| ISS04 data with another weighting of the groups (stellarator) | \(\tau_E= \frac{4.86\cdot10^{-12}\,{a}^{2.4}\,{R}^{0.64}\,{n}^{0.55}\,{B}^{0.9}\,{\iota}^{0.09}}{\,{P}^{0.57}}\) | correlation | empirical, [Dinklage 2007](https://doi.org/10.13182/FST07-A1281) | 20 % | same data as ISS04 | inputs: weights and grouping. **Disagreement:** transform exponent 0.09 against 0.41 |
| early law for heliotrons (stellarator) | \(\tau_E= \frac{2.64\cdot10^{-15}\,{a}^{2}\,{R}^{0.75}\,{n}^{0.69}\,{B}^{0.84}}{\,{P}^{0.58}}\) | correlation | empirical, [Stroth 1996](https://doi.org/10.1088/0029-5515/36/8/I11) | 20 % | heliotrons and torsatrons | experiment: few devices |
| LHD in hydrogen and deuterium (stellarator) | \(\tau_E= \frac{2.61\cdot10^{-16}\,{B}^{0.84}\,{n}^{0.76}}{\,{P}^{0.87}}\) | causal | empirical, [Yamada 2019](https://doi.org/10.1103/physrevlett.123.185001) | 5 % | LHD, beams, fixed size. Power degradation stronger than in ISS04 at up to twice the power | experiment: one device. **Disagreement:** JET H-mode rises as M^0.5 |
| ISS04, earlier version 3 (stellarator) | \(\tau_E= \frac{5.25\cdot10^{-12}\,{a}^{2.33}\,{R}^{0.64}\,{n}^{0.55}\,{B}^{0.85}\,{\iota}^{0.41}}{\,{P}^{0.61}}\) | correlation | empirical, [Yamada 2004](https://www.osti.gov/etdeweb/servlets/purl/20633172) | 20 % | \(a\) \(0.1\) to \(0.6\), \(R\) \(0.6\) to \(3.9\), configuration factor 1 for W7-AS at low transform | inputs: factor per configuration is fitted to the same data |
| ISS95 with the level of W7-AS (stellarator) | \(\tau_E= \frac{2.14\cdot10^{-11}\,{a}^{2.21}\,{R}^{0.65}\,{n}^{0.51}\,{B}^{0.83}\,{\iota}^{0.4}}{\,{P}^{0.59}}\) | correlation | empirical, [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a) | 20 % | \(a\) \(0.11\) to \(0.55\), \(R\) \(1.9\) to \(5.6\), \(\iota\) \(0.33\) to \(0.9\), W7-AS and W7-X | experiment: two devices |
| heliotron and torsatron data of ISS95 (stellarator) | \(\tau_E= \frac{3.39\cdot10^{-12}\,{a}^{2.06}\,{R}^{0.74}\,{n}^{0.53}\,{B}^{0.8}\,{\iota}^{0.39}}{\,{P}^{0.63}}\) | correlation | empirical, [Stroth 1996](https://doi.org/10.1088/0029-5515/36/8/I11) | 20 % | \(a\) \(0.15\) to \(0.27\), \(R\) \(0.9\) to \(2.2\), heliotrons and torsatrons | experiment: three devices |
| W7-AS alone (stellarator) | \(\tau_E= \frac{3.63\cdot10^{-11}\,{a}^{2.21}\,{R}^{0.74}\,{n}^{0.5}\,{B}^{0.73}\,{\iota}^{0.43}}{\,{P}^{0.54}}\) | correlation | empirical, [Stroth 1996](https://doi.org/10.1088/0029-5515/36/8/I11) | 20 % | \(a\) \(0.12\) to \(0.17\), \(R\) \(1.95\) to \(2.05\), \(n\) \(1.00\cdot10^{19}\) to \(1.00\cdot10^{20}\), \(B\) \(1.25\) to \(2.5\), \(\iota\) \(0.33\) to \(0.5\), W7-AS. Exponents of the radii taken from the common fit | experiment: one device |
| Lackner-Gottardi law in stellarator form (stellarator) | \(\tau_E= \frac{1.70\cdot10^{-13}\,{a}^{2}\,R\,{n}^{0.6}\,{B}^{0.8}\,{\iota}^{0.4}}{\,{P}^{0.6}}\) | correlation | empirical, [Stroth 1996](https://doi.org/10.1088/0029-5515/36/8/I11) | 20 % | \(a\) \(0.1\) to \(0.6\), \(R\) \(0.6\) to \(5.5\), plateau transport, transform at 2/3 of the radius | theory: plateau diffusivity with one fitted level |
| common fit to ASDEX Upgrade L-mode, W7-AS and W7-X (stellarator) | \(\tau_E= \frac{2.53\cdot10^{-11}\,{a}^{2.12}\,{R}^{0.72}\,{n}^{0.5}\,{B}^{0.8}\,{\iota}^{0.33}}{\,{P}^{0.6}}\) | correlation | empirical, [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a) | 20 % | \(a\) \(0.12\) to \(0.63\), \(R\) \(1.6\) to \(5.5\), \(n\) \(2.00\cdot10^{19}\) to \(7.50\cdot10^{19}\), \(B\) \(1.3\) to \(2.6\), \(\iota\) \(0.33\) to \(0.9\), \(P\) \(0.3\) to \(5\), wave-heated L-mode | experiment: three devices, size follows the device |
| gyro-Bohm law through ASDEX Upgrade, W7-AS and W7-X (stellarator) | \(\tau_E= \frac{3.54\cdot10^{-13}\,{a}^{2.2}\,{R}^{0.8}\,{n}^{0.6}\,{B}^{0.8}\,{\iota}^{0.6}}{\,{P}^{0.6}}\) | correlation | empirical, [Stroth 2021](https://doi.org/10.1088/1741-4326/abbc4a) | 20 % | \(a\) \(0.12\) to \(0.63\), \(R\) \(1.6\) to \(5.5\), \(n\) \(2.00\cdot10^{19}\) to \(7.50\cdot10^{19}\), \(B\) \(1.3\) to \(2.6\), \(\iota\) \(0.33\) to \(0.9\), \(P\) \(0.3\) to \(5\), wave-heated L-mode | theory: gyro-Bohm exponents are assumed |
| LHD at high density (stellarator) | \(\tau_E= \frac{6.27\cdot10^{-8}\,{a}^{2.333}\,{R}^{0.3333}\,{n}^{0.3333}\,{B}^{0.8}}{\,{P}^{0.3333}}\) | correlation | empirical, [Miyazawa 2006](https://doi.org/10.1088/0741-3335/48/2/010) | 20 % | \(a\) \(0.55\) to \(0.65\), \(R\) \(3.55\) to \(3.75\), \(B\) \(1\) to \(2\), \(P\) \(3\) to \(12\), \(n\) \(2.00\cdot10^{19}\) to \(1.20\cdot10^{20}\), temperature below about 0.9 keV, major radius 3.6 m | experiment: one device, size from similarity. **Disagreement:** weaker density dependence than ISS95 and ISS04 |
| factor of the geometry for stellarators with shear (stellarator) | \(g_s = 1+\exp\left[-\left(\frac{{A}^{-1}-0.19}{0.017}\right)^2\right]\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | exact | inverse aspect ratio of devices with shear | experiment: fitted to the sizes of few devices |
| factor of the geometry for shearless stellarators (stellarator) | \(g_0 = 1+3.78\exp\left[-\left(\frac{{R}^{1}}{1.22}\right)^1\right]\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | exact | width is half of the mean major radius 2.44 m of the database | experiment: fitted to the sizes of few devices |
| symbolic regression, devices with shear (stellarator) | \(\tau_s= \frac{2.23\cdot10^{-10}\,{a}^{2.53}\,{R}^{0.97}\,{n}^{0.45}\,{B}^{0.67}\,{\iota}^{0.5}\,g_s}{\,{P}^{0.6}}\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | factor 2 | \(a\) \(0.088\) to \(0.634\), \(R\) \(0.938\) to \(3.821\), \(P\) \(0.04\) to \(6.52\), \(n\) \(2.20\cdot10^{18}\) to \(3.43\cdot10^{20}\), \(B\) \(0.44\) to \(2.56\), \(\iota\) \(0.092\) to \(1.607\), power of ISS04 type times a factor of the geometry | experiment: differences between devices enter through their size alone |
| symbolic regression, shearless devices (stellarator) | \(\tau_0= \frac{1.66\cdot10^{-12}\,{a}^{2.24}\,{R}^{0.64}\,{n}^{0.57}\,{B}^{1.03}\,{\iota}^{0.37}}{\,{P}^{0.66}\,g_0}\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | factor 2 | \(a\) \(0.088\) to \(0.634\), \(R\) \(0.938\) to \(3.821\), \(P\) \(0.04\) to \(6.52\), \(n\) \(2.20\cdot10^{18}\) to \(3.43\cdot10^{20}\), \(B\) \(0.44\) to \(2.56\), \(\iota\) \(0.092\) to \(1.607\), power of ISS04 type times a factor of the geometry | experiment: differences between devices enter through their size alone |
| symbolic regression with shear (stellarator) | \(\tau_E= \tau_s\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | exact | ATF, CHS, Heliotron E, Heliotron J and LHD | experiment: few sizes |
| symbolic regression without shear (stellarator) | \(\tau_E= \tau_0\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | exact | W7-A, W7-AS and TJ-II | experiment: few sizes. **Disagreement:** ISS04 with factors fits these devices better, 2.50 against 4.32 ms |
| symbolic regression, whole database (stellarator) | \(\tau_E= 0.4798\,\tau_s+0.5289\,\tau_0\) | correlation | empirical, [Murari 2021](https://doi.org/10.1088/1741-4326/ac0cbb) | exact | both classes, each with about half the level of its own law | experiment: few sizes. **Disagreement:** ISS04 with factors fits better, 3.9 against 6.0 ms |
| confinement relative to ISS04 (stellarator) | \(f_{ren}= \frac{1.36\cdot10^{11}\,\tau_E\,{P}^{0.61}}{\,{a}^{2.28}\,{R}^{0.64}\,{n}^{0.54}\,{B}^{0.84}\,{\iota}^{0.41}}\) | definition | definition | exact | 0.5 to 1 in the database | nothing: definition |
| total over thermal pressure | \(G_f= 1+p_\alpha/p\) | causal | simulated, [Citrin 2023](https://doi.org/10.1088/1361-6587/acab2b) | 20 % | rule of transport models, local pressures, beta below the onset of ballooning modes. Not tested in stellarators | theory: one number stands for dilution, resonance and electromagnetic stabilisation. **Disagreement:** no stabilising resonance is expected for alpha particles at MeV energies |
| threshold times gain | \((R/L_{Ti})_{c,f}= \,(R/L_{Ti})_c\,G_f\) | definition | definition | exact | the rule that scales the gradient down is the same as one that scales the threshold up | nothing: definition |
| nonlinear calculations of two JET discharges (tokamak) | \(q_f/q_0= 0.22\) | causal | simulated, [Citrin 2013](https://doi.org/10.1103/physrevlett.111.155001) | factor 2 | fast ions of beams and ion cyclotron heating, low magnetic shear, gradients held fixed | theory: strongly nonlinear near the threshold, so the flux ratio does not transfer between plasmas |
| calculated for a hydrogen minority in W7-X (stellarator) | \(q_f/q_0= 0.35\) | causal | simulated, [Di Siena 2020](https://doi.org/10.1103/PhysRevLett.125.105002) | factor 2 | largest effect found, 6 % minority at the resonant temperature, adiabatic electrons | experiment: not measured |
| fit to iron injection in W7-X (stellarator) | \(\tau_I= \frac{1.43\cdot10^{-5}\,{n}^{0.2}}{\,{P_{aux}}^{0.4}}\) | correlation | empirical, [Wegner 2023](https://doi.org/10.1017/S0022377823000417), [Alcuson 2023](https://doi.org/10.1088/1741-4326/aceb76), [Takeiri 2017](https://doi.org/10.1088/1741-4326/aa7fc2) | factor 2 | electron cyclotron heating, turbulent plasmas, central density. Unit of the published coefficient taken as ms from the size of the data | theory: turbulent diffusion 100 times the neoclassical one, lost when turbulence is suppressed. **Disagreement:** up to 1 s when the density peaks and turbulence is reduced |
| fit to aluminium injection in W7-AS (stellarator) | \(\tau_I= \frac{7.29\cdot10^{-24}\,{n}^{1.2}\,{a}^{2.4}\,{B}^{0.3}}{\,{P_{aux}}^{0.8}}\) | correlation | empirical, [Wegner 2023](https://doi.org/10.1017/S0022377823000417) | factor 2 | \(n\) \(1.00\cdot10^{19}\) to \(1.00\cdot10^{20}\), normal confinement with electron cyclotron heating. Not above the threshold of the high density H-mode | experiment: one device, strong increase with density does not hold in W7-X |
| bound to the energy confinement time (stellarator) | \(\tau_I= 0.77\,\tau_E\) | correlation | empirical, [Langenberg 2018](https://doi.org/10.1088/1361-6587/aaeb74), [Wagner 2007](https://doi.org/10.1088/0741-3335/49/12B/S01) | 20 % | W7-X with turbulent transport. About 2 in the high density H-mode of W7-AS | experiment: one device per number |
| transition density of W7-AS (stellarator) | \(n_{HDH}= 1.67\cdot10^{20}\,{P}^{0.306}\) | correlation | empirical, [Wagner 2002](https://www-pub.iaea.org/MTCD/publications/PDF/csp_019c/pdf/ov2_4.pdf) | factor 2 | \(P\) \(0.7\) to \(2.45\), W7-AS with island divertor and beam heating, three points. No dependence on size and field known | experiment: one device of 1 m^3 |
| electron heat flux drives tungsten out (tokamak) | \(n_W(0.1)/n_W(0.5)= \frac{0.355}{\,{Q_e/Q}^{1.3}}\) | correlation | empirical, [Fajardo 2024](https://doi.org/10.1088/1741-4326/ad6f26) | factor 2 | \(Q_e/Q\) \(0.13\) to \(0.5\), ASDEX Upgrade H-modes with wave heating, heat flux at 0.25 of the radius. Own fit to values read from a figure, scatter 25 % | theory: neoclassical pinch depends on rotation and collisionality, both not in the law. **Disagreement:** ITER is predicted flat because the neoclassical pinch is negligible there |
