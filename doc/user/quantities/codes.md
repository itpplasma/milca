---
title: Codes and the quantities they deliver
---

<!-- Written by plasma_tables from knowledge/, do not edit. -->

| Quantity | Relation | Model | MILCA | Other codes |
|---|---|---|---|---|
| decay time of the slowest current mode | slowest diffusion mode of a cylinder, first zero of J0 squared | AN | current_diffusion | ASTRA, TRANSP |
| poloidal magnetic field | mean field of the current around an ellipse (tokamak) | EQ2 | gs_phase1 |  |
| safety factor | safety factor of a circular cylinder (tokamak) | EQ2 | gs_phase1 |  |
| safety factor | safety factor at 95 % flux with shape (tokamak) | EQ2 | gs_phase1 | EFIT, CHEASE, HELENA, FreeGS |
| change of the edge transform by a toroidal current | transform added by the bootstrap current | EQ3 | nested_equilibrium | VMEC, DESC, GVEC |
| normalised internal inductance | inductance of the current profile j0 (1-r^2/a^2)^nu (tokamak) | EQ2 | gs_phase1 |  |
| vertical field that holds the plasma ring | radial force balance of the ring (tokamak) | EQ2 | gs_free | EFIT, FreeGS |
| Shafranov shift of the axis | Shafranov shift at low beta (tokamak) | EQ2 | gs_phase1 | EFIT, CHEASE |
| Shafranov shift over minor radius | shift over minor radius from beta (tokamak) | EQ2 | gs_phase1 |  |
| Shafranov shift over minor radius | shift of a classical stellarator (stellarator) | EQ3 | nested_equilibrium | VMEC, HINT, SPEC, DESC |
| Shafranov shift over minor radius | shift of a partly optimised stellarator (stellarator) | EQ3 | nested_equilibrium | VMEC, HINT |
| largest stable -d ln p/d ln r with closed field lines | interchange limit, ideal closure (tokamak) | LIN | ideal_cylinder |  |
| largest stable -d ln p/d ln r with closed field lines | interchange limit, collisionless closure (tokamak) | LIN | ideal_cylinder |  |
| largest plasma current for the external kink | external kink m = n = 1 (tokamak) | LIN | ideal_cylinder | DCON, KINX, MISHKA, CASTOR |
| largest plasma current for the external kink | external kink m = 2 at edge safety factor 2 (tokamak) | EMP | ideal_cylinder | DCON, KINX, MISHKA, CASTOR, ELITE |
| largest stable pressure gradient | local interchange in a cylinder | LIN | ideal_mercier | TERPSICHORE, COBRAVMEC |
| largest stable pressure gradient | local interchange in a torus (tokamak) | LIN | ideal_mercier | TERPSICHORE, COBRAVMEC |
| largest stable beta | ideal ballooning, optimised profiles (tokamak) | LIN | ballooning_s_alpha | BALOO, HELENA, COBRA |
| largest stable beta | ballooning limit of the s-alpha model (tokamak) | AN | ballooning_s_alpha |  |
| largest stable beta | ideal kink without wall (tokamak) | LIN | mhd_stability | ERATO, PEST, DCON, KINX, MARS-F, CASTOR |
| largest stable beta | ideal kink without wall, peaked current (tokamak) | LIN | mhd_stability | DCON, KINX, MARS-F |
| beta at which the shift reaches half the minor radius | equilibrium limit of a tokamak at fixed current (tokamak) | EQ2 | gs_phase1 |  |
| beta at which the shift reaches half the minor radius | equilibrium limit of a classical stellarator (stellarator) | EQ3 | nested_equilibrium | HINT, SPEC, PIES, VMEC |
| beta at which the shift reaches half the minor radius | equilibrium limit of a partly optimised stellarator (stellarator) | EQ3 | nested_equilibrium | HINT, SPEC, PIES, VMEC |
| largest stable beta | beta reached before confinement degrades, constant (stellarator) | EMP |  | M3D-C1, TERPSICHORE, CAS3D, COBRAVMEC |
| largest controllable elongation | elongation with feedback, constant (tokamak) | EMP | gs_free | TSC, CREATE, FreeGS |
| resonant or non-axisymmetric field over B in the plasma | amplification of a field near the ideal limit (tokamak) | LIN | gs_response_3d | GPEC, MARS-F, M3D-C1, VMEC, CASTOR3D |
| growth rate of the resistive wall mode | resistive wall mode without rotation (tokamak) | LIN | resistive_wall | MARS-F, MARS-K, MISK, CASTOR3D, VALEN, NIMROD |
| rotation times Alfven time needed to stabilise the wall mode | rotation that stabilises the wall mode, constant (tokamak) | EMP |  | MARS-F, MARS-K, MISK |
| growth rate of the vertical instability | vertical instability on the wall time (tokamak) | LIN | vertical_stability | TSC, CREATE, DINA, JOREK, M3D-C1, NIMROD |
| linear growth rate of a tearing mode | tearing mode with constant flux (tokamak) | AN | reduced_tearing | CASTOR, MARS-F, M3D-C1, NIMROD, JOREK, PDD, RDCON |
| linear growth rate of a tearing mode | tearing mode with a viscous layer (tokamak) | AN | reduced_tearing | TM1, M3D-C1, JOREK |
| growth rate of the resistive internal kink | resistive internal kink at large drive | AN | reduced_tearing | CASTOR, M3D-C1, NIMROD, JOREK |
| full width of a magnetic island | width from the reconnected field (tokamak) | EQ3 | island_diagnostics |  |
| full width of a magnetic island | width from the reconnected field with transform (stellarator) | EQ3 | island_diagnostics | SPEC, HINT, PIES, SIESTA |
| island width over distance of the resonances | overlap of neighbouring islands (tokamak) | EQ3 | island_diagnostics |  |
| resonant radial field over B that is reconnected | field that penetrates a rotating plasma | AN | resonance_range | MARS-F, M3D-C1, KAMEL, MEPHIT, TM1, SLAYER |
| reconnection time of the visco-resistive layer | visco-resistive layer time (tokamak) | AN | resonance_range | SLAYER, TM1, KAMEL |
| change of the edge transform by a toroidal current | transform change that moves a resonance by the island width (stellarator) | EQ3 | nested_equilibrium |  |
| island width at which parallel conduction flattens the temperature | balance of parallel and perpendicular conduction | AN | island_heat | JOREK, M3D-C1, TM1 |
| full width of a magnetic island | saturated neoclassical island (tokamak) | AN | island_closure | TM1, NIMROD, JOREK, M3D-C1, XTOR |
| poloidal beta below which the neoclassical mode decays | marginal poloidal beta (tokamak) | AN | island_closure | TM1, NIMROD, DK-NTM |
| poloidal beta below which the neoclassical mode decays | onset follows the poloidal gyroradius (tokamak) | EMP |  | DK-NTM, RDK-NTM |
| duration of the temperature crash | complete reconnection with a resistive sheet | AN | reduced_tearing | M3D-C1, JOREK, NIMROD |
| duration of the temperature crash | fast reconnection independent of resistivity | MF |  | TM1, M3D-C1, XTOR |
| time between sawtooth crashes | period from resistive reheating (tokamak) | EMP | current_diffusion | TRANSP, ASTRA |
| radius of the sawtooth inversion | inversion radius (tokamak) | EMP | current_diffusion |  |
| n = 1 overlap field over B at the onset of a locked mode | regression over seven tokamaks (tokamak) | EMP | scaling_law | GPEC, TM1, M3D-C1, MARS-Q |
| n = 1 overlap field over B at the onset of a locked mode | regression without H-mode (tokamak) | EMP | scaling_law | GPEC, TM1 |
| n = 1 overlap field over B at the onset of a locked mode | torque balance with a visco-resistive layer (tokamak) | AN | kl_torque_balance | TM1, NIMROD, MARS-Q |
| n = 2 overlap field over B at the onset of a locked mode | regression over three tokamaks, n = 2 (tokamak) | EMP | scaling_law | GPEC, TM1 |
| edge overlap field over B at the suppression of edge localised modes | edge overlap that covers 95 % of the thresholds, constant (tokamak) | EMP |  | GPEC, MARS-F, TM1, M3D-C1, JOREK |
| edge overlap field over B at the suppression of edge localised modes | regression of the suppression threshold (tokamak) | EMP |  | GPEC |
| the same without plasma | resonant field of a misplaced coil | AN | coils_3d | MAKEGRID, FOCUS, SIMSOPT |
| edge mode amplitude over B | edge modes of LHD against Lundquist number (stellarator) | EMP |  | FAR3D, M3D-C1, JOREK |
| alpha over thermal pressure at which fishbones start | calculated for ITER at 15 MA (tokamak) | MHD |  | XTOR-K, M3D-K |
| time between sawtooth crashes | long sawteeth with alpha particles (tokamak) | EMP |  | ASTRA, TRANSP with a trigger model |
| standard deviation of the coil shape that doubles the symmetry error | regression of filament coils of 6182 configurations (stellarator) | AN |  | SIMSOPT |
| duration of the fast loss of thermal energy | fast thermal quench, short end (tokamak) | EMP | milca_jorek | JOREK, M3D-C1, NIMROD |
| linear decay time of the current | lower bound of the current quench (tokamak) | EMP | milca_jorek | JOREK, DINA, TSC, M3D-C1 |
| linear decay time of the current | decay of an inductance over a resistance (tokamak) | AN | current_quench | JOREK, DINA, GO, DREAM |
| toroidal peaking of the halo current | upper bound of peaking times halo fraction (tokamak) | EMP |  | JOREK, M3D-C1, NIMROD, DINA |
| vertical force on the vessel | vertical force with current squared (tokamak) | EMP | milca_jorek | JOREK, M3D-C1, DINA, TSC |
| horizontal force on the vessel | horizontal force with current and field (tokamak) | EMP |  | JOREK, M3D, NIMROD, CarMa0NL |
| amplitude of a locked mode that starts the thermal quench | mode amplitude at the start of the thermal quench (tokamak) | EMP |  | JOREK, M3D-C1 |
| electric field below which no runaway electrons exist | relativistic friction field (tokamak) | AN | current_quench | CODE, DREAM, CQL3D, LUKE |
| logarithm of the avalanche gain | largest avalanche gain from the poloidal flux (tokamak) | AN | current_quench | DREAM, GO, JOREK, CODE |
| logarithm of the avalanche gain | largest avalanche gain in a quasi-axisymmetric stellarator (stellarator) | AN | current_quench | DREAM |
| share of the electrons that run away in the thermal quench | electrons too fast to cool with the bulk | FK | current_quench | CODE, DREAM, GO |
| loss time of relativistic electrons in a stochastic field | diffusion along stochastic field lines | AN |  | DREAM, ASCOT5 |
| shift of the orbit of a relativistic electron from its flux surface | drift of passing relativistic electrons | AN | boozer_orbit |  |
| mean energy of an avalanche of runaway electrons | energy gained during one e-folding of the avalanche | AN |  | CODE, DREAM |
| Coulomb logarithm | electron Coulomb logarithm | COLL |  | all transport codes |
| energy at which electrons and ions slow a fast ion equally | equal friction on electrons and ions | COLL |  | NUBEAM, ASCOT, BEAMS3D |
| slowing-down time on electrons | friction of fast ions on electrons | COLL |  | NUBEAM, ASCOT, BEAMS3D, RABBIT |
| transit frequency of thermal ions | definition | FORM | orbit_spectrum |  |
| bounce frequency of deeply trapped thermal ions | bounce motion at the field minimum | BA | orbit_spectrum | NEO-RT |
| toroidal precession of deeply trapped thermal ions by the magnetic drift | toroidal precession of deeply trapped ions (tokamak) | BA | orbit_spectrum | NEO-RT, ORBIT |
| effective fraction of trapped particles | effective trapped fraction at large aspect ratio | NEO |  | every bootstrap formula |
| radial width of the orbit of a barely trapped thermal ion | width from the canonical momentum (tokamak) | DK | orbit_spectrum | GORILLA, ORBIT, ASCOT, NEO-RT |
| width of thermal ion orbits near the magnetic axis | width of orbits near the axis (tokamak) | DK |  | FORTEC-3D, GORILLA, NEO-RT |
| radial excursion of a ripple-trapped ion before its poloidal rotation reverses the drift | excursion of a ripple-trapped ion limited by poloidal ExB rotation (stellarator) | BA |  | EUTERPE, FORTEC-3D, GORILLA |
| resistivity without trapped particles | Spitzer resistivity with electron collisions | COLL |  | SPITZER in all transport codes |
| parallel resistivity | trapped particles carry no current (tokamak) | NEO | dk_surface_profile, current_diffusion | NEO, NCLASS, TORAX |
| parallel resistivity | trapped particles in the collisionless limit, older fit (tokamak) | NEO |  | ONETWO, ASTRA |
| neoclassical ion heat diffusivity | banana regime (tokamak) | NEO | dk_surface_profile, neoclassical_surfaces | NEO, NCLASS, NEO-2, SFINCS |
| neoclassical ion heat diffusivity | plateau regime, independent of collisions | NEO |  | NEO, SFINCS, DKES |
| neoclassical ion heat diffusivity | Pfirsch-Schluter regime | NEO |  | NEO, SFINCS |
| neoclassical electron heat diffusivity | electrons in the banana regime (tokamak) | NEO |  | NEO, NCLASS |
| neoclassical particle diffusivity | ambipolar particle diffusion, banana regime (tokamak) | NEO |  | NEO, NCLASS |
| neoclassical particle diffusivity | ambipolar particle diffusion, Pfirsch-Schluter regime (tokamak) | NEO |  | NEO |
| neoclassical electron heat diffusivity | electrons in the 1/nu regime (stellarator) | NEO | wells_eps_eff, dk_surface_profile, neoclassical_surfaces | NEO, NEO-2, SFINCS, DKES, MONKES |
| neoclassical particle diffusivity | electrons in the 1/nu regime (stellarator) | NEO |  | NEO, NEO-2, SFINCS, DKES |
| neoclassical ion heat diffusivity | ions in the 1/nu regime (stellarator) | NEO |  | NEO, NEO-2 |
| neoclassical ion heat diffusivity | ions in the sqrt(nu) regime (stellarator) | NEO |  | SFINCS, DKES, GSRAKE, KNOSOS |
| neoclassical ion heat diffusivity | ions in the nu regime (stellarator) | NEO |  | SFINCS, DKES |
| ratio of electron to ion temperature above which the electron root appears | transition to the electron root (stellarator) | DK |  | EUTERPE, NEOTRANSP |
| coefficient of the pressure gradient in the bootstrap current | fit to the drift-kinetic code NEO | NEO | dk_surface_profile, neoclassical_surfaces | NEO, SIMSOPT, TORAX |
| bootstrap current density | current driven by the pressure gradient (tokamak) | NEO | bootstrap_current, dk_surface_profile, neoclassical_surfaces | NEO, NCLASS, NEO-2, SFINCS |
| bootstrap over plasma current | global scaling (tokamak) | NEO |  | systems codes |
| bootstrap current density | tokamak formula in a quasisymmetric stellarator (stellarator) | NEO |  | SIMSOPT, SFINCS, DESC |
| bootstrap current | scaling without symmetry (stellarator) | NEO | bootstrap_current, dk_surface_profile, neoclassical_surfaces | NEO-2, SFINCS, DKES, NTSS |
| radial electric field | radial force balance of the ions (tokamak) | MF | dk_ambipolar_profile | every analysis of charge exchange spectroscopy |
| radial electric field | field well at the edge of the H-mode (tokamak) | NEO |  | NEOART, HAGIS |
| poloidal speed of the main ions | neoclassical poloidal flow, banana regime (tokamak) | NEO | dk_surface_profile, neoclassical_surfaces | NEO, NCLASS, NEO-2 |
| radial electric field | ambipolar field with ions in the sqrt(nu) regime (stellarator) | NEO | dk_ambipolar_profile | SFINCS, DKES, NTSS, EUTERPE |
| radial electric field | ambipolar field with electrons in the 1/nu regime (stellarator) | NEO |  | SFINCS, DKES, EUTERPE, PENTA |
| resonant or non-axisymmetric field over B in the plasma | field change seen by a displaced flux surface (tokamak) | LIN | ntv_profile | GPEC, MARS-F, M3D-C1 |
| torque density of a non-axisymmetric field | 1/nu regime (tokamak) | BA | ntv_profile | NEO-2, NEO-RT, GPEC, MARS-Q, NTVTOK, FORTEC-3D |
| torque density of a non-axisymmetric field | sqrt(nu) regime (tokamak) | BA | ntv_profile | NEO-2, SFINCS, NTVTOK |
| torque density of a non-axisymmetric field | superbanana plateau, resonance of ExB and magnetic precession (tokamak) | BA | orbit_spectrum, ntv_profile | NEO-RT, GPEC |
| torque density of a non-axisymmetric field | nu regime of detrapping and superbananas (tokamak) | BA |  | NTVTOK |
| rotation at which the torque of the static field vanishes, positive against the current | offset in the 1/nu regime (tokamak) | NEO | ntv_profile | NEO-2, NTVTOK |
| sum of all torques | sum of torques (tokamak) | TR | kl_torque_balance |  |
| toroidal angular velocity | steady rotation from torque and momentum confinement (tokamak) | TR | kl_torque_balance |  |
| density gradient minus temperature screening | inward drive minus temperature screening (tokamak) | NEO |  | NEO, NCLASS, NEOART, FACIT |
| normalised impurity density gradient R/L_nz | source-free equilibrium of the impurity (tokamak) | NEO |  | NEO, STRAHL |
| normalised impurity density gradient R/L_nz | accumulation by an inward electric field (stellarator) | NEO |  | SFINCS, EUTERPE, FORTEC-3D |
| orbit width of fast ions near the axis | width of wide orbits in the core (tokamak) | DK |  | ASCOT, ORBIT, GORILLA |
| ripple above which banana orbits become stochastic | overlap of ripple resonances of banana orbits (tokamak) | BA |  | TRANSP, ORBIT, ASCOT |
| lost fraction of the fast-ion energy | losses grow with the ripple above the threshold (tokamak) | DK |  | ASCOT, ORBIT |
| lost fraction of the fast-ion energy | losses fall with alignment of the second invariant (stellarator) | BA |  | SIMPLE, ANTS, ASCOT, BEAMS3D |
| relative deviation of the flux from its local value | error of local transport | DK |  | FORTEC-3D, EUTERPE, XGC, GORILLA, PERFECT |
| electron heat diffusivity of a stochastic field | quasilinear transport along a stochastic field | DK |  | XGC, EMC3, E3D |
| effective heat diffusivity | gyro-Bohm transport with the global level of W7-X, W7-AS and ASDEX Upgrade | RPT |  | ASTRA, TORAX |
| effective heat diffusivity | critical gradient model | RPT | profile_transport | ASTRA, TORAX |
| effective heat diffusivity | reduction of gyro-Bohm transport in small devices | GK |  | GTC, ORB5, GENE, GENE-3D |
| linear growth rate of the dominant drift instability | growth of ion temperature gradient modes above threshold | GK | gk_tube_eik, gk_tube_turb | GENE, CGYRO, GS2, GX, stella, TGLF, QuaLiKiz |
| critical gradient R/L_Ti of ion temperature gradient modes | linear threshold at flat density (tokamak) | AN |  | GENE, GS2, CGYRO |
| critical gradient R/L_Te of trapped electron modes | threshold of trapped electron modes (tokamak) | GK |  | GS2 |
| critical gradient R/L_Te of electron temperature gradient modes | threshold of electron temperature gradient modes (tokamak) | GK |  | GENE |
| part of a zonal flow left after collisionless damping | zonal flow left in a tokamak (tokamak) | GK |  | GENE, EUTERPE, GTC |
| part of a zonal flow left after collisionless damping | zonal flow left in a stellarator (stellarator) | GK |  | GENE, EUTERPE, stella, CAS3D-K |
| growth rate reduced by flow shear | linear quench rule (tokamak) | GK |  | GYRO, TGLF, QuaLiKiz |
| heat flux through a flux surface | power through the plasma surface | TR |  | ASTRA, TRANSP, JINTRAC, TORAX |
| ion temperature | central ion temperature of electron-heated W7-X plasmas (stellarator) | EMP |  | GENE-3D, KNOSOS, Tango |
| diffusivity of the toroidal momentum | momentum follows heat (tokamak) | TR |  | ASTRA, JINTRAC, TRANSP |
| momentum over ion heat diffusivity | Prandtl number, independent of the plasma parameters (tokamak) | EMP |  | GKW, QuaLiKiz |
| inward momentum pinch -R V/chi_phi | pinch number of momentum (tokamak) | EMP |  | GKW, GS2, QuaLiKiz |
| particle diffusivity | particle diffusivity as a fraction of the heat diffusivity | TR |  | ASTRA, JINTRAC |
| impurity diffusivity | turbulent impurity diffusivity follows heat | EMP |  | STRAHL, QuaLiKiz, GKW |
| confinement time times ion gyrofrequency | similarity of the confinement time | DIM | scaling_law |  |
| energy confinement time | L-mode against field from quasilinear transport (tokamak) | GF |  | ASTRA with TGLF-SAT2 |
| energy confinement time | L-mode against size from quasilinear transport (tokamak) | GF |  | ASTRA with TGLF-SAT2 |
| energy confinement time | IPB98(y,2), ELMy H-mode (tokamak) | EMP | scaling_law |  |
| energy confinement time | ITPA20, ELMy H-mode (tokamak) | EMP | scaling_law |  |
| energy confinement time | ITPA20-IL, ITER-like subset (tokamak) | EMP | scaling_law |  |
| energy confinement time | regression with a level and trends per device (tokamak) | EMP | scaling_law |  |
| rise of the critical ion temperature gradient by fast ions | total over thermal pressure | GK |  | GENE, QuaLiKiz, TGLF |
| ion heat flux with fast ions over that without at the same gradients | nonlinear calculations of two JET discharges (tokamak) | GK |  | GENE |
| ion heat flux with fast ions over that without at the same gradients | calculated for a hydrogen minority in W7-X (stellarator) | GK |  | GENE |
| confinement time of a trace impurity in the core | fit to iron injection in W7-X (stellarator) | EMP |  | STRAHL, pySTRAHL |
| confinement time of a trace impurity in the core | fit to aluminium injection in W7-AS (stellarator) | EMP |  | STRAHL |
| tungsten density at 0.1 over that at half radius | electron heat flux drives tungsten out (tokamak) | EMP |  | ASTRA, TGLF, FACIT |
| largest density at the edge of the confined plasma | limit by resistive interchange turbulence (tokamak) | EDGE |  | GBS |
| pedestal width in normalised poloidal flux | width at the kinetic ballooning limit (tokamak) | MHD |  | EPED |
| pedestal pressure over poloidal magnetic pressure | peeling-ballooning limit at given width (tokamak) | MHD |  | ELITE, MISHKA, GATO |
| total pressure at the top of the pedestal | both limits together (tokamak) | MHD | height.py | EPED |
| length of the field line from the midplane to the target | half the way around the torus for q turns (tokamak) | EDGE |  | field line tracing |
| length of the field line from the midplane to the target | island divertor (stellarator) | EDGE |  | EMC3 |
| ion speed at the sheath entrance | Bohm speed | EDGE |  | PIC codes |
| concentration of the seeded impurity in the divertor | nitrogen at a target temperature of 4 eV (tokamak) | EDGE | divertor_detachment | extended-lengyel |
| concentration of the seeded impurity in the divertor | radiation against conduction along the field (tokamak) | EDGE |  | SOLPS-ITER, SOLEDGE3X |
| depth in which recycled neutrals are ionised | ionisation length of recycled neutrals | EDGE |  | EIRENE, DEGAS2, KN1D |
| penetration depth of a pellet over minor radius | ablation by electrons of the plasma | EMP | pellet_fuelling | PAM, HPI2 |
| measured electric field at which runaway electrons appear | observed threshold of runaway electrons (tokamak) | FK |  | CODE, DREAM, LUKE |
| divertor power over peak heat flux, all targets | island divertor of W7-X (stellarator) | EMP |  | EMC3-EIRENE |
| decay length of the parallel heat flux at the outer midplane | probes at the outer midplane of W7-X (stellarator) | EMP |  | EMC3-EIRENE |
| negative triangularity beyond which no edge localised modes occur | second stability closed at the edge (tokamak) | MHD |  | BALOO, ELITE |
| reactivity of D-T in a Maxwellian plasma | fit to evaluated cross sections | NUC | pp_fusion_export (p-p chain only) | PROCESS, TRANSP, ASTRA |
| fusion power | fusion power from pressure, profile and volume | ZD |  | PROCESS, TRANSP, ASTRA, TORAX |
| share of the fast ion power that heats ions | classical slowing down | COLL | neutral_beam |  |
| pressure of the slowing down fast ions | pressure of slowing down alpha particles | COLL |  | PROCESS, ASCOT5, NUBEAM |
| frequency of the toroidal Alfven eigenmode | centre of the toroidal gap (tokamak) | MHD | alfven_continuum, alfven_global | NOVA, LIGKA, AE3D |
| frequency of the toroidal Alfven eigenmode | centre of the toroidal gap (stellarator) | MHD | ideal_alfven_vmec, alfven_continuum | AE3D, STELLGAP, CKA |
| linear drive of the mode by fast ions over its frequency | drive by the gradient of the fast ion pressure | DK |  | NOVA-K, LIGKA, ORB5, GTC, HYMAGYC |
| lost fraction of the fast-ion energy | losses predicted for ITER and SPARC (tokamak) | DK |  | ASCOT5, NUBEAM with RBQ, OFMC, SPIRAL |
| lost fraction of the fast-ion energy | losses of optimised reactor designs (stellarator) | DK | boozer_orbit_scan, orbit_spectrum | SIMPLE, ASCOT5, BEAMS3D |
| bremsstrahlung power | bremsstrahlung of the volume | RX |  | PROCESS, ADAS, Aurora |
| line and recombination power inside the separatrix | impurity radiation | RX |  | ADAS, Aurora, STRAHL, PROCESS |
| synchrotron power lost to the wall | fit to transport of cyclotron waves (tokamak) | RX |  | PROCESS, EXACTEC, CYTRAN |
| synchrotron power lost to the wall | tokamak fit used for a stellarator (stellarator) | RX |  | PROCESS |
| effective cross section for ionisation of beam atoms | ionisation of fast hydrogen atoms | FORM | neutral_beam | BEAMS3D, NUBEAM, OFMC, FIDASIM |
| density times cross section times path of the beam | density times cross section times path | FORM | neutral_beam |  |
| share of the beam that crosses the plasma | attenuation along the beam | FORM | neutral_beam | BEAMS3D, NUBEAM, BBNBI |
| torque of neutral beams | momentum of the beam | FORM | neutral_beam | NUBEAM, ASCOT5, OFMC |
| density times radius times driven current over power | beam current drive with central electron temperature (tokamak) | COLL | neutral_beam | ACCOME, OFMC, NUBEAM, ASCOT5 |
| normalised efficiency of electron cyclotron current drive | effective charge at central deposition | COLL |  | TRAVIS, GRAY, TORBEAM, TORAY, CQL3D |
| density times radius times driven current over power | ion cyclotron current drive (tokamak) | COLL |  | PROCESS, TORIC |
| density times radius times driven current over power | lower hybrid current drive (tokamak) | COLL |  | PROCESS, LUKE, GENRAY, CQL3D |
| highest electron density for electron cyclotron heating | ordinary mode at the first harmonic | FORM |  | TRAVIS, GRAY, TORBEAM |
| highest electron density for electron cyclotron heating | extraordinary mode at the second harmonic | FORM |  | TRAVIS, GRAY, TORBEAM |
| highest electron density for electron cyclotron heating | ordinary mode at the second harmonic | FORM |  | TRAVIS, GRAY, TORBEAM |
| optical depth of the plasma for electron cyclotron waves | absorption of the X2 mode, the O1 mode has half of it | FK | ec_heating | TRAVIS, GRAY, TORBEAM, raytrax |
| optical depth of the plasma for electron cyclotron waves | absorption of the O2 mode | FK | ec_heating | TRAVIS, GRAY, TORBEAM, raytrax |
| resistance of the plasma ring | uniform ring (tokamak) | CIR | current_diffusion |  |
| resistance of the plasma ring | design guideline with trapped electrons (tokamak) | NEO |  | PROCESS |
| loop voltage in the flat top | Ohm law of the ring in the flat top (tokamak) | CIR | current_diffusion |  |
| self inductance of the plasma ring | circular ring (tokamak) | CIR |  | FreeGS, CREATE, TokaMaker |
| flux lost in the resistance during current rise | Ejima scaling of the current rise (tokamak) | EMP |  | PROCESS, METIS, ASTRA |
| highest field at the conductor | decay with 1/R from the inner leg (tokamak) | CIR |  | PROCESS, SIMSOPT |
| highest field at the conductor | modular coils of reactor designs (stellarator) | CIR | coil_box_vacuum | PROCESS, SIMSOPT, MAKEGRID |
| distance of coils and plasma edge | field gradient on the plasma surface (stellarator) | CIR | coil_modes | REGCOIL, SIMSOPT, ONSET |
| field harmonic at the plasma over that at the coil | decay of a field harmonic from coil to plasma | CIR | coil_modes | SIMSOPT, REGCOIL |
| mean neutron power per first wall area | neutron power over plasma surface (tokamak) | ZD | neutron_load |  |
| mean neutron power per first wall area | neutron power over plasma surface (stellarator) | ZD | neutron_load | PROCESS, OpenMC |
| largest neutron power per first wall area | peaking of the wall load (stellarator) | ZD | neutron_load | PROCESS, OpenMC, MCNP |
| largest neutron power per first wall area | peaking of the wall load (tokamak) | ZD | neutron_load | OpenMC, MCNP |
| displacements per atom in steel per year of full power | damage of steel by neutrons | NUC | neutron_load | MCNP, OpenMC, FISPACT |
| burnt over injected tritium | reactions against losses in the core | ZD |  | SOLPS-ITER, JINTRAC |
| tritium atoms bred per burnt one | detailed blanket designs | NUC |  | MCNP, OpenMC |
| heat delivered to the power cycle | heat of blanket, wall and divertor | ZD |  | PROCESS, SYCOMORE |
| electric power for pumps, cryogenics and buildings | pumps, cryogenics, buildings | ZD |  | PROCESS |
| largest value of the gradient -r d beta_alpha/dr | classical slowing down without modes | DK |  | NUBEAM, ASCOT5 |
| gradient -r d beta_alpha/dr at which Alfven modes start to grow | ion Landau and trapped electron damping (tokamak) | DK |  | NOVA-C, RBQ, TGLF-EP, ALPHA |
| share of the alpha particles moved out of the inner half radius | ITER base case, alpha particles alone (tokamak) | DK |  | TGLF-EP, ALPHA, RBQ |
| share of the alpha particles moved out of the inner half radius | ITER base case with beams of 1 MeV (tokamak) | DK |  | TGLF-EP, ALPHA |
| saturated radial field of an Alfven eigenmode over B | saturation by trapping of fast ions in the wave | DK |  | ORB5, LIGKA, HAGIS, MEGA |
| saturated radial field of an Alfven eigenmode over B | level measured in present tokamaks (tokamak) | DK |  | NOVA, MEGA |
| alpha diffusivity by drift waves over the heat diffusivity | averaging over the orbit weakens drift waves | GK |  | GS2, GKW, GTC, GYRO |
| toroidal electric field for a Townsend avalanche | Townsend avalanche in hydrogen isotopes (tokamak) | CIR |  | DYON |
| auxiliary power that carries the plasma through the radiation of light impurities | ITER against prefill pressure (tokamak) | ZD |  | DYON |
