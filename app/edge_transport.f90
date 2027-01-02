program edge_transport_main
    ! Steady temperatures of electrons and ions from the axis to the wall and the heat load
    ! of the targets (docs/transport-3d.md) for a tokamak, a perturbed tokamak or a
    ! stellarator with any wall, next to the reduction of the same mesh to one dimension.
    ! Reads a case file and writes into csv_dir: <case_id>_profiles.csv (averages over the
    ! surfaces), <case_id>_loads.csv (one row per wall triangle of one field period),
    ! <case_id>_strips.csv (mean and largest value around the torus),
    ! <case_id>_nodes.csv (the solution on the nodes of one field period) and
    ! <case_id>_summary.csv.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_atoms_3d, only: ionisation_ev, atoms_solve, ln_rate, charges_power
    use milca_atoms_kinetic_3d, only: atoms_recombined, atoms_correction
    use milca_charge_states_3d, only: impurity_t, charge_states_solve, mixture
    use milca_edge_state_file, only: state_file_t
    use milca_field_aligned_solver, only: fa_solver_t
    use milca_core_closure, only: closed_surface_t, surface_follow, neoclassical_ions, &
        ripple_t, ripple_conduction
    use milca_edge_atomic_data, only: atomic_data_t, atomic_eval, atomic_remainder, ATOMIC_OK, &
        ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E
    use milca_edge_atomic_fits, only: bohdansky
    use milca_edge_atomic_readers, only: atomic_read_adf11, atomic_read_amjuel, &
        atomic_read_milca
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, bg3d_cells, BG_NF, BG_PHI, BG_N, BG_T, &
        BG_U, BG_RHO
    use milca_edge_case, only: geometry_read, geometry_write, geometry_setup, field, mesh, &
        axis, tag_names
    use milca_edge_cooling_rate, only: cooling_species, cooling_rate_smooth, COOLING_OK
    use milca_edge_cells, only: edge_cells_t, cells_build, cells_quads, cells_read, cell_of, cell_volume, cell_centre
    use milca_edge_impurity_mc, only: RATES_DATA
    use milca_edge_impurity_surface, only: imp_wall_t, wall_response, WALL_DATA_SET, &
        flux_maxwell_yield, emission_energy_max
    use milca_edge_field, only: edge_scaled_field_t
    use milca_edge_probes, only: probe_table_t, probe_read, probe_weights, probe_write, &
        sheath_density, along_strip, P_NE, P_TE, P_TI, P_FLOW, P_PHI
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_targets, only: mesh_inside
    use milca_aligned_mesh, only: aligned_cells_t, aligned_build, aligned_onto, aligned_open, aligned_rims, aligned_corners
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_grid_t, fa_build, fa_boxes, fa_cut, fa_onto, &
        fa_from, fa_toward, FA_OK
    use milca_heat_3d, only: heat_model_t, heat_state_t, heat_coulomb, heat_solve, &
        heat_response, HEAT_OK
    use milca_flow_3d, only: flow_model_t, flow_state_t, flow_work_t, flow_solve, flow_response, flow_residual, &
        density_gauge, linear_mean, flow_leak, side_ions, speed, volt
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_result_t, mc_run, &
        mc_recycling_source_t, mc_point_source_t, mc_wall_source_t, MC_OK, MC_CORE, MC_IONISED, &
        MC_TIME, MC_LOST, &
        CELL_NUMBER, CELL_IONISED, CELL_POWER, CELL_BORN, CELL_ELECTRON, CELL_MOLECULES, &
        CELL_ENERGY, CELL_ENERGY_MOLECULES, CELL_MOMENTUM, CELL_N, mc_molecules_t, TRI_COUNT, &
        TRI_ENERGY, TRI_COS, TRI_YIELD, TRI_DEPOSIT, TRI_BOUND
    use milca_transport_profiles, only: fa_label_t, label_build, shell_mean, radial_mesh, &
        wall_load, free_path_length, plasma_nodes, flute_factor, flux_from
    use milca_species, only: qe => elementary_charge_si
    use milca_result_io, only: run_t, runtime_git
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), electron_kg = 9.1093837015e-31_dp
    type(run_t) :: run
    ! &benchmark_case
    character(len=16) :: case_id = ''
    character(len=256) :: title = '', observables = '', reference = ''
    ! &plasma: density (axis - edge)(1 - rho^2)^exponent + edge inside rho = 1, decaying
    ! outside as particles that leave with the speed exit_m_s; heat of electrons and ions
    ! with the profile exp(-(rho/heat_width)^2) inside rho = 1; chi of electrons and ions
    ! inside and outside rho = 1, known to the relative error chi_error. The plasma ends
    ! where the density falls below the share vacuum of that at the edge, with the decay
    ! length decay_m beyond. A long mean free path conducts over 0.3 of an open line and over
    ! free_length_m of a closed one, or by the collisional law if that is negative.
    ! particles_s > 0 [1/s] solves density and flow as well: the particles enter with the
    ! profile exp(-((rho - particle_rho)/particle_width)^2) and diffuse with d_core_m2_s and
    ! d_edge_m2_s, parallel momentum with viscosity_ratio times that. The density above is
    ! then the first guess. The classical viscosity along the field is limited to the share
    ! stress_limit of the ion pressure, 0 leaves it out. coulomb_log > 0 replaces the
    ! logarithm calculated at every node.
    ! limit_form, 'smooth' 1/(1 + x^2)^(1/2) or 'harmonic' 1/(1 + x), is what remains of heat and
    ! stress at x times their limits. thermal_force_limited lets the thermal force of the electrons
    ! fall with their heat. coulomb_log_cold takes the logarithm of cold electrons everywhere.
    character(len=8) :: limit_form = 'smooth'
    ! Density at the wall from the 'momentum' on the way there or that of the 'cell', and density
    ! that flows along the field, the 'mean' flux of both ends or that 'upstream'.
    ! Momentum leaves through a plate with the speed at the 'plate' or the 'mean' of it and the last cell.
    character(len=8) :: wall_density = 'momentum', flow_density = 'mean', wall_speed = 'plate'
    ! Share of the first-order part of the flow along the field between similar cells.
    real(dp) :: flow_damping = 1
    ! centrifugal_drift = F leaves the centrifugal force of the flow out of the magnetic drifts.
    logical :: centrifugal_drift = .true.
    ! drift_stress = F leaves the flow across the field out of the stress.
    logical :: thermal_force_limited = .false., coulomb_log_cold = .false., drift_stress = .true.
    ! low_collisionality weakens the conduction (1) and the stress (2) of the ions along the field
    ! on the closed surfaces of an axisymmetric field as their collisions become rare.
    logical :: low_collisionality(2) = .false.
    ! flute_limit > 1 lets these coefficients and chi grow away from the outboard midplane as
    ! 1/|grad psi|^2, up to this factor, as fluctuations constant along the field line do in
    ! an axisymmetric field. The values given then hold at the outboard midplane.
    ! potential solves the electric potential with these from the balance of currents, with
    ! the diffusivity d_current_m2_s across the field and, inside rho = 1, the field that
    ! balances the ion pressure with the poloidal flow poloidal_flow dTi/dr/(e B). drifts
    ! scales E x B and the magnetic drifts, which act outside rho = drift_rho.
    ! exchange_rho > 0 lets electrons and ions exchange heat outside this radius only. Then each
    ! species carries its power_w across it, as across the inner boundary of an edge code.
    ! inner_at_m, outer_at_m and private_at_m = R, Z cut the plasma of an axisymmetric field at the
    ! magnetic surfaces through these places inside the separatrix, outside of it and in the
    ! private region, as edge codes do. At the inner one the density is inner_density_m3, the flow
    ! along the field zero, each species has one temperature and receives power_w, and atoms do not
    ! come back. side_leak(1) n c_s of the ions, which return as atoms, and the heat
    ! side_leak(2) n c_s T of each species leave at the outer one. Only the drifts pass the
    ! private one, and the outer one as well, and ions that are lost there return as atoms.
    real(dp) :: inner_at_m(2) = 0, outer_at_m(2) = 0, private_at_m(2) = 0, inner_density_m3 = 0, &
        side_leak(2) = 0
    ! neoclassical adds the heat conduction of the ions in an axisymmetric field inside
    ! rho = 1 and replaces poloidal_flow, both from the profiles in one dimension.
    logical :: neoclassical = .false.
    ! ripple > 0, the effective ripple to the power 3/2, adds the heat conduction of trapped
    ! particles of a stellarator there, with the toroidal harmonic of |B|/B over the inverse
    ! aspect ratio and E_r = ripple_electric T_i/(e a).
    real(dp) :: ripple = 0, ripple_harmonic = 1, ripple_electric = 2
    ! impurity_charge > 0 follows the charge states of a trace of this nuclear charge and
    ! impurity_mass_u, impurity_s [1/s] of them ionised about rho = impurity_rho with the width
    ! particle_width, with ADF11 files of ionisation, recombination, line and recombination
    ! radiation.
    integer :: impurity_charge = 0
    real(dp) :: impurity_mass_u = 12.011_dp, impurity_s = 1e20_dp, impurity_rho = 1.02_dp
    character(len=256) :: impurity_files(5) = ''
    ! carbon_wall replaces this trace by the carbon of the wall, impurity_charge = 6, in the rounds
    ! of atom_rounds. Every ion of the fuel releases chemical_yield atoms at the temperature
    ! wall_k. Ions and atoms of the fuel and of carbon sputter more. Carbon that meets the wall
    ! stays there. Its ions take energy from the electrons, dilute the fuel and change the
    ! collisions. A fifth of impurity_files, charge exchange with atoms of the fuel, is optional.
    ! carbon_inertia brings new ions of it to the speed of the others by friction, and with
    ! carbon_friction its charges rub on each other and not on the fuel alone.
    logical :: carbon_wall = .false., carbon_inertia = .false., carbon_friction = .false.
    real(dp) :: chemical_yield = 0.035_dp
    ! impurity_radiates cools the electrons with this trace, in rounds of impurity and plasma.
    ! Instead radiator_share of the density radiates as the element radiator.
    logical :: impurity_radiates = .false.
    character(len=2) :: radiator = 'C'
    real(dp) :: radiator_share = 0
    ! It radiates outside of the radius radiator_rho and has been in the plasma for
    ! radiator_ne_tau [s/m^3], which is short in front of a wall.
    real(dp) :: radiator_rho = 0, radiator_ne_tau = 5e16_dp
    ! atom_files, ADF11 files of ionisation, recombination, lines, recombination radiation and
    ! charge exchange of hydrogen, add atoms of the fuel: recycling is the share of the ions
    ! that returns from the wall, pump the share of the atoms meeting the wall that stays,
    ! release_ev the energy of the others, atom_limit the largest flux over that of a
    ! Maxwellian. atom_markers > 0 follows as many atoms through the plasma, next to the fluid
    ! in the same plasma, and writes <case_id>_atoms.csv. atom_rounds > 0 repeats this as many
    ! times and gives the plasma the sources of the particles in place of those of the fluid.
    ! density_separatrix_m3 > 0 multiplies particles_s to meet this density at rho = 1, as a
    ! mean over the surface or, with density_place_m = R, Z, next to the place of a measurement.
    ! reflection_files, tables of the shares of particles and of energy that the wall reflects
    ! over energy and angle to the normal, let these particles bounce, and also the ions, which
    ! have fallen through the sheath and arrive at the angle ion_angle_deg. ion_impact =
    ! 'maxwellian' instead draws every ion from the flux of a Maxwellian that drifts along the
    ! field with the speed of sound, and then lets it fall through the sheath. side_release =
    ! 'reflected' treats the ions through the outer boundary in the same way, without drift and
    ! sheath, so that the ions not reflected return as those at the wall do, and not as atoms of
    ! the temperature of the plasma. side_files, like reflection_files, are those of this boundary
    ! if its wall is of another material.
    character(len=10) :: ion_impact = 'angle', side_release = 'atoms'
    ! mirror, the share of the reflected particles that leave as from a mirror and so keep their
    ! motion along the wall. The others forget it and leave with a cosine distribution.
    real(dp) :: mirror = 0
    ! molecule_file, a data file with the reactions of AMJUEL named in setup_molecules, lets the
    ! atoms that are not reflected leave the wall as molecules of its temperature wall_k.
    character(len=256) :: reflection_files(2) = '', side_files(2) = '', molecule_file = ''
    ! hydrogen_file, of the same kind, replaces the first four atom_files by the reactions 2.1.5 and
    ! 2.1.8 of AMJUEL, and for the particles the exchange of charge by 3.1.8 of HYDHEL, which
    ! depends on the energy of the atom.
    character(len=256) :: hydrogen_file = ''
    ! pump_of_all lets the wall keep the share pump of all atoms and not only of those that it does
    ! not reflect.
    logical :: pump_of_all = .false.
    real(dp) :: wall_k = 1160
    real(dp) :: ion_angle_deg = 60
    character(len=256) :: atom_files(5) = ''
    real(dp) :: recycling = 1, pump = 0, release_ev = 3, atom_limit = 0.7_dp, &
        density_separatrix_m3 = 0, density_place_m(2) = 0
    ! ion_markers > 0 follows as many ions from the sources of the plasma to the wall through
    ! its density, temperature, flow and potential, with drifts and without, and writes
    ! <case_id>_ions.csv and _ion_strips.csv. They diffuse with the uniform d_edge_m2_s, so
    ! not together with flute_limit.
    ! early_markers > 0 are followed instead of atom_markers in all but the last five rounds, whose
    ! means halve the noise of the earlier ones each time.
    integer :: atom_markers = 0, atom_rounds = 0, ion_markers = 0, early_markers = 0
    ! Once a round changes ln T, ln n and u/speed by less than rounds_settled, only the last five
    ! follow. Each halves what is left, so an error of about rounds_settled/32 remains. 0 makes
    ! all of atom_rounds.
    real(dp) :: rounds_settled = 0
    ! conduction_ratio > 0 replaces all this by the linear equation of uniform coefficients
    ! 0 = conduction_ratio dT/ds^2 + laplace_perp T for the power leaving the closed lines
    ! [EMC3-Lite, Eq. (4.2) of Harrer 2026], with exit_m_s = sheath(1) c_s/chi [1/m], and
    ! writes the loads of the wall.
    real(dp), parameter :: usual_log = 15
    logical :: potential = .false.
    real(dp) :: density_axis_m3 = 5e19_dp, density_edge_m3 = 2e19_dp, density_exponent = 1, &
        exit_m_s = 3e4_dp, power_w(2) = [1e6_dp, 1e6_dp], heat_width = 0.4_dp, &
        chi_core_m2_s(2) = 1, chi_edge_m2_s(2) = 1, chi_error = 0.3_dp, &
        mass_kg = 3.3435837768e-27_dp, coulomb_log = 0, free_length_m = 10, &
        flux_limit(2) = [0.2_dp, 1.0_dp], sheath(2) = [4.5_dp, 2.5_dp], vacuum = 0.01_dp, &
        decay_m = 0.02_dp, particles_s = 0, particle_rho = 1, particle_width = 0.05_dp, &
        d_core_m2_s = 0.3_dp, d_edge_m2_s = 0.3_dp, viscosity_ratio = 1, &
        stress_limit = 0.5_dp, conduction_ratio = 0, d_current_m2_s = 0.01_dp, poloidal_flow = 1.17_dp, &
        d_current_per_ev = 0, secondary_electrons = 0, &
        exchange_rho = 0, drifts = 0, drift_rho = 0.9_dp, flute_limit = 0
    ! &numerics: nodes in R and Z over the box, planes around the torus, steps of the field
    ! line between them, nodes of the interpolation in each direction; step of the lines
    ! that measure the length to the wall and the length that counts as closed; nodes on
    ! lines shorter than shortest_m are left out, which gives every plane its own box with
    ! margin_m around the lines longer than lmax_m
    integer :: grid_nodes(2) = [60, 100], planes = 16, substeps = 8, order = 6, knots = 31
    real(dp) :: grid_r_m(2) = -1, grid_z_m(2) = 0, dphi = 2*pi/360, lmax_m = 300, &
        shortest_m = 0, margin_m = 0.1_dp, tolerance = 1e-8_dp
    ! start_csv, the <case_id>_nodes.csv of a run with the same fields, possibly on a coarser
    ! grid, replaces the path from a plasma at rest.
    ! probe_csv, rows of r_m,phi_rad,z_m,surface, asks for <case_id>_probes.csv: the plasma
    ! there with its slopes and its derivatives in the logarithm of chi_e, chi_i, d,
    ! viscosity (viscosity_ratio), power, density at the separatrix,
    ! loss = 1 - recycling and radiator. surface is a name of the wall, or empty.
    character(len=256) :: csv_dir = 'output', start_csv = '', probe_csv = ''
    ! cells_file, if given, replaces the grid by cells along the magnetic surfaces of an axisymmetric
    ! field: lines of '#', the number of corners and of cells, R Z [m] of each corner and the
    ! numbers of the four corners of each cell. The sides between corners 1 and 2 and between 3 and
    ! 4 lie on surfaces, the others across them, at a plate if no cell follows. The innermost
    ! closed cells hold the state of the inner boundary of inner_at_m, and the conditions of outer_at_m
    ! and private_at_m apply to the other sides without a neighbour. The particles see the plasma of
    ! the cell they are in and none outside. grid_nodes only serve the radius.
    character(len=256) :: cells_file = ''
    ! Every round of atom_rounds leaves <case_id>_rounds.dat. continue_rounds goes on from there
    ! if this file exists, also towards a larger atom_rounds.
    logical :: continue_rounds = .false.
    namelist /benchmark_case/ case_id, title, observables, reference
    namelist /plasma/ density_axis_m3, density_edge_m3, density_exponent, exit_m_s, power_w, &
        heat_width, chi_core_m2_s, chi_edge_m2_s, chi_error, mass_kg, coulomb_log, &
        free_length_m, flux_limit, sheath, vacuum, decay_m, particles_s, particle_rho, &
        particle_width, d_core_m2_s, d_edge_m2_s, viscosity_ratio, stress_limit, flute_limit, &
        limit_form, wall_density, flow_density, wall_speed, flow_damping, centrifugal_drift, thermal_force_limited, coulomb_log_cold, drift_stress, low_collisionality, &
        conduction_ratio, potential, d_current_m2_s, d_current_per_ev, secondary_electrons, &
        poloidal_flow, exchange_rho, drifts, drift_rho, &
        inner_at_m, outer_at_m, private_at_m, inner_density_m3, side_leak, &
        neoclassical, ripple, ripple_harmonic, ripple_electric, &
        impurity_charge, impurity_mass_u, impurity_s, impurity_rho, impurity_files, &
        impurity_radiates, carbon_wall, carbon_inertia, carbon_friction, chemical_yield, &
        radiator, radiator_share, radiator_rho, radiator_ne_tau, &
        atom_files, recycling, pump, pump_of_all, release_ev, &
        atom_limit, atom_markers, early_markers, rounds_settled, atom_rounds, reflection_files, side_files, &
        molecule_file, hydrogen_file, wall_k, &
        ion_angle_deg, ion_impact, side_release, mirror, ion_markers, density_separatrix_m3, &
        density_place_m
    namelist /numerics/ grid_nodes, planes, substeps, order, knots, grid_r_m, grid_z_m, dphi, &
        lmax_m, shortest_m, margin_m, tolerance, csv_dir, &
        start_csv, probe_csv, continue_rounds, cells_file
    type(fa_mesh_t) :: m, radial
    type(fa_label_t) :: label
    type(flow_model_t) :: model, model1
    type(heat_state_t) :: state, state1
    type(flow_state_t) :: flow, flow1
    !> Means of the particles over the rounds and the last round that is complete.
    real(dp), allocatable :: mean_tally(:, :)
    integer :: rounds_done = 0
    integer :: last_round = huge(1)    ! that rounds_settled leaves
    real(dp) :: moved = 1    ! largest change of ln T, ln n and u/speed by the last round
    !> Heat of the ions and push without the atoms of carbon.
    real(dp), allocatable :: heat_alone(:), push_alone(:)
    !> Charges of the carbon in the last plasma and the factors of their balance.
    !> Charges of the last round and what their inertia and friction keep, unallocated without.
    real(dp), allocatable :: last_charges(:, :), last_flight(:, :, :)
    type(fa_solver_t) :: carbon_factors
    real(dp), allocatable :: dy(:, :, :), rho(:), table(:, :), ions(:, :)
    character(len=:), allocatable :: commit, tree, path
    integer :: unit, st, csv, i, j
    logical :: ok
    !> Power that the atoms carry away from the wall.
    real(dp) :: launched_w = 0
    type(mc_molecules_t), allocatable :: mol
    !> Charge exchange of atoms by Ti and their energy, with hydrogen_file.
    type(atomic_data_t) :: beam
    !> Places of the grid beyond the surfaces that cut the plasma, by (R, Z), and the radius rho
    !> of the inner one.
    integer, parameter :: BEYOND_OUTER = 1, BEYOND_PRIVATE = 2, BEYOND_INNER = 3
    integer, allocatable :: beyond(:, :)
    !> Direction in (R, Z) across the surfaces, away from the middle of the plasma.
    real(dp), allocatable :: outward(:, :)
    !> Distance [m] of the nodes of the whole plasma from the outer boundary.
    real(dp), allocatable :: margin(:), above(:)
    !> Its nodes behind the inner surface and those of them that hold one density and temperature.
    logical, allocatable :: behind(:), held(:)
    !> Weights of the density at the inner surface.
    real(dp), allocatable :: at_inner(:)
    real(dp) :: inner_rho = 0
    logical :: cut, hollow
    !> Those of cells_file.
    type(edge_cells_t) :: tiles
    !> Carbon of the wall: atoms and ions of every charge [m^-3] per node, ions into the wall [1/s]
    !> per charge and leg, yields of the fuel and of carbon.
    real(dp), allocatable :: carbon(:, :), carbon_lost(:, :)
    type(atomic_data_t) :: sputter(2)
    !> Atoms per second released chemically, by ions of the fuel, ions of carbon, atoms of the
    !> fuel and atoms of carbon, those that come back and those ionised, ions that leave
    !> beside the plasma.
    real(dp) :: carbon_from(8) = 0
    real(dp), parameter :: carbon_bond_ev = 7.37_dp, carbon_u = 12.011_dp, &
        amu = 1.66053906892e-27_dp
    real(dp) :: seconds(3)

    call run%start('edge_transport')
    call read_group('benchmark_case')
    call read_group('plasma')
    call read_group('geometry')
    call read_group('numerics')
    if (run%argument_count() /= 0) error stop 'usage: edge_transport --config CASE'
    call run%open_resolved(unit)
    write (unit, nml=benchmark_case)
    write (unit, nml=plasma)
    call geometry_write(unit)
    write (unit, nml=numerics)
    call run%close_resolved(unit)
    call execute_command_line('mkdir -p output '//trim(csv_dir))
    call runtime_git(commit, tree, 'edge_transport')
    path = trim(csv_dir)//'/'//trim(case_id)

    call geometry_setup(run%config_path)
    call clock(seconds(1))
    call setup_nodes()
    if (conduction_ratio > 0) then
        allocate (state%wall(2, m%nlegs), source=0.0_dp)
        call label_build(label, m, field, mesh, 1.0_dp, conduction_ratio, exit_m_s, dphi, &
            lmax_m, ok, flux=state%wall(1, :))
        if (.not. ok) error stop 'edge_transport: linear heat equation'
        print '(a, f8.4)', ' share of the source at the wall', sum(state%wall)/label%volume
        state%wall = state%wall*sum(power_w)/sum(state%wall)
        open (newunit=csv, file=path//'_summary.csv', status='replace', action='write')
        call header()
        write (csv, '(a)') 'quantity,value,error'
        call write_loads()
        stop
    end if
    call clock(seconds(2))
    call reduce()
    allocate (state1%y(2, radial%n), source=log(500.0_dp))
    call one_dimension()
    if (neoclassical .or. ripple > 0) call add_neoclassical()
    ! A flat hot start: any variation along the field lines would drive heat that no wall
    ! can take, so the solution in one dimension does not serve.
    allocate (state%y(2, m%n), source=log(500.0_dp))
    call heat_solve(m, model%heat_model_t, state, st, tolerance, verbose=.true.)
    if (st /= HEAT_OK) error stop 'edge_transport: heat balance'
    if (particles_s > 0 .or. hollow) then
        call solve_flow()
    else
        allocate (dy(2, m%n, 2))
        call heat_response(m, model%heat_model_t, state, dy, st)
    end if
    if (st /= HEAT_OK) error stop 'edge_transport: response'
    call clock(seconds(3))
    call write_profiles()
    call write_nodes()
    if (carbon_wall) then
        call write_carbon()
    else if (impurity_charge > 0 .and. particles_s > 0) then
        call write_impurity()
    end if
    if (atom_markers > 0 .and. allocated(model%atoms)) call atoms_as_particles()
    if (ion_markers > 0 .and. potential) call ions_as_particles()
    call write_loads()
contains

    subroutine read_group(group)
        character(*), intent(in) :: group
        integer :: ios
        character(len=256) :: msg
        ios = 0; msg = ''
        call run%open_config(unit)
        if (run%has_config()) then
            select case (group)
            case ('benchmark_case')
                read (unit, nml=benchmark_case, iostat=ios, iomsg=msg)
            case ('plasma')
                read (unit, nml=plasma, iostat=ios, iomsg=msg)
            case ('geometry')
                call geometry_read(unit, ios, msg)
            case default
                read (unit, nml=numerics, iostat=ios, iomsg=msg)
            end select
        end if
        call run%close_config(unit, group, ios, msg)
    end subroutine read_group

    ! Heat, with sources of particles also density and flow, on the mesh in rho.
    subroutine one_dimension()
        if (hollow) then
            ! The reduction has no inner boundary.
            state1%y = ieee_value(1.0_dp, ieee_quiet_nan)
            return
        end if
        call heat_solve(radial, model1%heat_model_t, state1, st, tolerance)
        if (st /= HEAT_OK) error stop 'edge_transport: heat balance in one dimension'
        if (.not. particles_s > 0) return
        flow1%y = reshape([(state1%y(:, i), model1%ln_n(i), 0.0_dp, i=1, radial%n)], &
            [4, radial%n])
        call flow_solve(radial, model1, flow1, st, tolerance)
        if (st /= HEAT_OK) error stop 'edge_transport: flow in one dimension'
        state1%y = flow1%y(:2, :); model1%ln_n = flow1%y(3, :)
    end subroutine one_dimension

    ! Coefficients and profiles in turn. Next to the axis the width of the orbits exceeds the
    ! radius, and at the X-point q diverges, so the outermost surfaces followed count there.
    subroutine add_neoclassical()
        integer, parameter :: rounds = 60
        type(closed_surface_t) :: surface(knots)
        type(ripple_t) :: trapped
        real(dp) :: anomalous(2, knots), chi(2, knots), old(2, knots), ion
        integer :: inner, outer, round
        inner = count(rho < 0.1_dp) + 1; outer = count(rho < 0.98_dp)
        allocate (ions(2, knots), source=0.0_dp)
        if (neoclassical) call follow_surfaces(surface, inner, outer)
        associate (core => label%rho < 0.1_dp)
            trapped = ripple_t(ripple, ripple_harmonic, ripple_electric, &
                sum(m%vol*m%x(1, :), mask=core)/sum(m%vol, mask=core), 0.0_dp, &
                sqrt(sum(m%vol*sum(m%b**2, 1), mask=core)/sum(m%vol, mask=core)))
        end associate
        trapped%minor = sqrt(label%volume/(2*pi**2*trapped%major))
        anomalous = model1%chi
        do round = 1, rounds
            old = chi
            chi = 0
            do i = inner, outer
                associate (n => exp(model1%ln_n(i)), te => exp(state1%y(1, i)), &
                        ti => exp(state1%y(2, i)))
                    if (ripple > 0) call ripple_conduction(trapped, rho(i)*trapped%minor, &
                        mass_kg, n, te, ti, chi(:, i))
                    ion = 0
                    if (neoclassical) call neoclassical_ions(surface(i), mass_kg, n, te, ti, &
                        ion, ions(2, i))
                    chi(2, i) = chi(2, i) + ion
                end associate
            end do
            chi(:, :inner - 1) = spread(chi(:, inner), 2, inner - 1)
            chi(:, outer + 1:) = spread(chi(:, outer), 2, knots - outer)
            ! chi ~ T^(7/2) in a ripple: the full step would overshoot.
            if (round > 1) chi = old + (chi - old)/merge(4, 1, ripple > 0)
            model1%chi = anomalous + merge(chi, 0.0_dp, spread(rho < 1, 1, 2))
            call one_dimension()
            if (round == 1) cycle
            if (maxval(abs(chi - old)) < 1e-6_dp*maxval(model1%chi)) exit
        end do
        if (round > rounds) error stop 'edge_transport: neoclassical coefficients'
        ions(2, :inner - 1) = ions(2, inner); ions(2, outer + 1:) = ions(2, outer)
        do i = 1, m%n
            if (label%rho(i) < 1) model%chi(:, i) = model%chi(:, i) + &
                [at_radius(chi(1, :), label%rho(i)), at_radius(chi(2, :), label%rho(i))]
        end do
        do i = 1, 3
            print '(a, f5.2, a, 2f9.4, a, f8.3)', ' rho', 0.25_dp*i, &
                ': collisional chi of electrons and ions [m^2/s]', at_radius(chi(1, :), &
                0.25_dp*i), at_radius(chi(2, :), 0.25_dp*i), ', k', at_radius(ions(2, :), 0.25_dp*i)
        end do
    end subroutine add_neoclassical

    subroutine follow_surfaces(surface, inner, outer)
        type(closed_surface_t), intent(inout) :: surface(:)
        integer, intent(in) :: inner, outer
        real(dp) :: r_of(knots), centre(2)
        call magnetic_axis(centre)
        call midplane(centre, r_of)
        do i = inner, outer
            call surface_follow(field, centre, [r_of(i), centre(2)], 0.02_dp, surface(i), ok)
            if (.not. ok) error stop 'edge_transport: open surface inside rho = 1'
        end do
    end subroutine follow_surfaces

    ! Shape of the closed surface through each node. One that does not close within 40 turns
    ! about the torus lies at the separatrix, where the collisions are not rare.
    subroutine closed_surfaces()
        type(closed_surface_t) :: surface
        real(dp) :: centre(2)
        integer :: a
        logical :: closed
        if (neoclassical) error stop &
            'edge_transport: low_collisionality and neoclassical are the same transport'
        call magnetic_axis(centre)
        model%slow = low_collisionality
        allocate (model%surface(2, m%n), source=0.0_dp)
        !$omp parallel do schedule(dynamic, 16) private(surface, closed)
        do a = 1, m%n
            if (label%rho(a) >= 1 .or. label%rho(a) < 0.1_dp) cycle
            call surface_follow(field, centre, m%x([1, 3], a), 0.02_dp, surface, closed)
            if (closed) model%surface(:, a) = [surface%slender, surface%connection]
        end do
        if (all(model%surface(1, :) <= 0)) error stop &
            'edge_transport: low_collisionality finds no closed surface'
        a = maxloc(model%surface(1, :), 1)
        print '(a, i7, f8.4, f9.3)', ' nodes on closed surfaces, outermost r/R and length of line', &
            count(model%surface(1, :) > 0), model%surface(:, a)
    end subroutine closed_surfaces

    subroutine magnetic_axis(centre)
        real(dp), intent(out) :: centre(2)
        real(dp) :: b(3), c(3), jac(3, 3)
        integer :: s
        ! The mean of the nodes inside lies near the axis even where the plasma begins at an
        ! inner surface. A search from the innermost node there can end at another zero.
        centre = [(sum(m%x(i, :), label%rho < 1)/count(label%rho < 1), i=1, 3, 2)]
        do i = 1, 10
            call field%eval([centre(1), 0.0_dp, centre(2)], b, s, jac)
            centre = centre - [jac(3, 3)*b(1) - jac(1, 3)*b(3), jac(1, 1)*b(3) - jac(3, 1)*b(1)]/ &
                (jac(1, 1)*jac(3, 3) - jac(1, 3)*jac(3, 1))
        end do
        call field%eval([centre(1), 0.0_dp, centre(2)], b, s)
        call field%eval([0.0_dp, centre(1), centre(2)], c, st)
        if (norm2([b(2) + c(1), b(1) - c(2), b(3) - c(3)]) > 1e-9_dp*norm2(b)) &
            error stop 'edge_transport: closed surfaces need an axisymmetric field'
    end subroutine magnetic_axis

    ! Major radius outside of the axis at the knots of rho, from the nodes next to its height.
    subroutine midplane(centre, r_of)
        real(dp), intent(in) :: centre(2)
        real(dp), intent(out) :: r_of(:)
        real(dp) :: height, below(2), above(2)
        integer :: a
        height = minval(abs(m%x(3, :) - centre(2)))*(1 + 1e-6_dp)
        do i = 1, size(r_of)
            below = [centre(1), 0.0_dp]; above = [huge(1.0_dp), huge(1.0_dp)]
            do a = 1, m%n
                if (m%x(1, a) < centre(1) .or. abs(m%x(3, a) - centre(2)) > height) cycle
                if (label%rho(a) <= rho(i) .and. m%x(1, a) > below(1)) &
                    below = [m%x(1, a), label%rho(a)]
                if (label%rho(a) > rho(i) .and. m%x(1, a) < above(1)) &
                    above = [m%x(1, a), label%rho(a)]
            end do
            r_of(i) = below(1) + (above(1) - below(1))*(rho(i) - below(2))/(above(2) - below(2))
        end do
    end subroutine midplane

    pure real(dp) function at_radius(f, x)
        real(dp), intent(in) :: f(:), x
        real(dp) :: t
        integer :: j0
        t = min(x/rho(2), knots - 1.0_dp)
        j0 = min(int(t), knots - 2)
        at_radius = f(j0 + 1)*(1 - t + j0) + f(j0 + 2)*(t - j0)
    end function at_radius

    ! Density, flow and temperatures together, from the temperatures at given density.
    subroutine solve_flow()
        real(dp), allocatable :: all(:, :, :), bounce(:, :), first(:, :), launch(:), leaves(:, :)
        character(9), allocatable :: responses(:)
        real(dp) :: first_step
        logical :: begun, same, again
        begun = .false.; same = .false.; again = .false.
        first_step = 1e-14_dp
        if (atom_rounds > 0 .and. (atom_files(1) == '' .or. atom_markers < 1)) error stop &
            'edge_transport: atom_rounds need atom_files and atom_markers'
        call setup_losses()
        if (any(low_collisionality)) call closed_surfaces()
        allocate (flow%y(merge(5, 4, potential) + merge(1, 0, allocated(model%atoms)), m%n), &
            source=0.0_dp)
        flow%y(:2, :) = state%y
        flow%y(3, :) = model%ln_n
        if (potential) then
            model%drift = drifts
            ! Inside, the mean free path is too long for the drift heat fluxes of a fluid. The
            ! transport by drifts there belongs to the coefficients.
            model%drifting = min(max((label%rho - drift_rho)/0.05_dp, 0.0_dp), 1.0_dp)
            model%ds = 0*model%d + d_current_m2_s
            model%ds_per_ev = d_current_per_ev
            model%secondary = secondary_electrons
            ! Between inner boundary and separatrix the currents alone set the field.
            model%ambipolar = merge(1.0_dp, 0.0_dp, label%rho < 1 .and. .not. hollow)
            model%poloidal = 0*model%d + poloidal_flow
            if (neoclassical) model%poloidal = [(at_radius(ions(2, :), label%rho(i)), i=1, m%n)]
            ! Below 1.7 Te the thermal force would call for huge currents of electrons.
            flow%y(5, :) = 2.5_dp*exp(state%y(1, :))/volt
        end if
        if (start_csv /= '') then
            call plasma_from(start_csv, same)
            ! On the same nodes the potential has settled already. Between two grids it settles
            ! while the plasma hardly moves.
            if (potential) first_step = merge(1e-7_dp, 1e-10_dp, same)
            begun = .true.
        else if (allocated(model%atoms)) then
            flow%y(size(flow%y, 1), :) = flow%y(3, :) - 5
        end if
        if (continue_rounds .and. atom_rounds > 0) inquire (file=path//'_rounds.dat', exist=again)
        if (allocated(model%atoms) .and. start_csv == '' .and. .not. again) then
            call first_atoms()
            begun = .true.
        end if
        if (again) then
            call pass_rounds(writing=.false.)
            print '(a, i4)', ' goes on after round', rounds_done
        else if (atom_rounds > 0 .and. start_csv /= '') then
            ! The particles start in this plasma, which may be one with particles already. The
            ! plasma with fluid atoms may be far from both.
            allocate (flow%wall(3, m%nlegs), flow%plate(4, m%nlegs), first(size(flow%y, 1), m%n))
            call flow_residual(m, model, flow%y, first, ok, wall=flow%wall, plate=flow%plate)
            if (.not. ok) error stop 'edge_transport: start_csv is no plasma of this case'
        else
            ! Particles change this plasma, so that they need no exact one.
            call flow_solve(m, model, flow, st, merge(max(tolerance, 1e-2_dp), tolerance, &
                atom_rounds > 0), max_iterations=500, verbose=.true., begun=begun, &
                first_step=merge(first_step, 1e-5_dp, potential))
            if (st /= HEAT_OK) error stop 'edge_transport: flow'
        end if
        if (impurity_charge > 0 .and. impurity_radiates) call radiating_impurity()
        if (atom_rounds > 0) call kinetic_atoms()
        responses = [character(9) :: 'chi_e', 'chi_i', 'd']
        if (probe_csv /= '') then
            responses = [responses, 'viscosity', 'power    ']
            if (allocated(model%gauge)) responses = [responses, 'density  ']
            if (allocated(model%atoms)) responses = [responses, 'loss     ']
            if (radiator_share > 0) responses = [responses, 'radiator ']
        end if
        allocate (all(size(flow%y, 1), m%n, size(responses)), leaves(m%nlegs, size(responses)))
        call flow_response(m, model, flow, responses, all, st, wall=leaves)
        if (st /= HEAT_OK) error stop 'edge_transport: response'
        dy = all(:2, :, :3)
        if (probe_csv /= '') call write_probes(responses, all, leaves)
        state%y = flow%y(:2, :); model%ln_n = flow%y(3, :)
        state%wall = flow%wall(:2, :); state%side = flow%side(:2)
        state%defect = flow%defect(1); state%iterations = flow%iterations
        ! Ions become atoms on the wall, which keeps the energy of the ionisation and gives that
        ! of the released atoms.
        if (allocated(model%atoms)) then
            allocate (launch(m%nlegs))
            launch = qe*recycling*released_ev()*flow%wall(3, :)
            if (atom_rounds > 0) then
                bounce = ions_bounce(wall_of_atoms(reflection_files))
                launch = launch + qe*(bounce(3, :) - released_ev()*bounce(2, :))
            end if
            state%wall(2, :) = state%wall(2, :) + qe*ionisation_ev*flow%wall(3, :) - launch
            launched_w = sum(launch)
        end if
    end subroutine solve_flow

    ! The plasma at the places in probe_csv with the derivatives in the coefficients. At a wall
    ! the density is that at the sheath, from the ions that arrive along the field.
    subroutine write_probes(names, all, leaves)
        character(*), intent(in) :: names(:)
        real(dp), intent(in) :: all(:, :, :), leaves(:, :)
        type(probe_table_t) :: t
        integer, allocatable :: near(:), strip(:)
        real(dp), allocatable :: w(:, :), load(:, :), flux(:, :), s(:), f(:)
        real(dp) :: b(3), along(2), slope, at, far, d, sine
        integer :: p, k, e, nk, tri, status, row_of(5)
        logical :: known
        call probe_read(trim(probe_csv), t, known)
        if (.not. known) error stop 'edge_transport: probe_csv'
        nk = size(names)
        allocate (t%v(3 + nk, 5, size(t%x, 2)), source=0.0_dp)
        allocate (flux(1 + nk, mesh%nstrip), load(1 + nk, mesh%ntri), f(1 + nk))
        call wall_load(m, transpose(reshape([flow%wall(3, :), leaves], [m%nlegs, 1 + nk])), field, &
            mesh, 5, load)
        flux = 0
        do tri = 1, mesh%ntri
            if (mesh%strip(tri) > 0) flux(:, mesh%strip(tri)) = flux(:, mesh%strip(tri)) + load(:, tri)
        end do
        row_of = 0
        row_of([P_TE, P_TI, P_NE, P_FLOW]) = [1, 2, 3, 4]
        if (potential) row_of(P_PHI) = 5
        do p = 1, size(t%x, 2)
            call probe_weights(m, t%x(1, p), t%x(3, p), near, w, known)
            if (.not. known) error stop 'edge_transport: probe outside of the plasma'
            do e = 1, 5
                if (row_of(e) == 0) cycle
                t%v(:3, e, p) = matmul(flow%y(row_of(e), near), w)
                do k = 1, nk
                    t%v(3 + k, e, p) = dot_product(all(row_of(e), near, k), w(:, 1))
                end do
                if (e <= P_TI) then
                    t%v(1, e, p) = exp(t%v(1, e, p))
                    t%v(2:, e, p) = t%v(1, e, p)*t%v(2:, e, p)
                else
                    t%v(:, e, p) = t%v(:, e, p)*merge(speed, volt, e == P_FLOW)
                end if
            end do
            if (t%surface(p) == '') cycle
            strip = pack([(k, k=1, mesh%nstrip)], [(tag_names(mesh%strip_tag(k)) == &
                t%surface(p) .and. flux(1, k) > 0, k=1, mesh%nstrip)])
            if (size(strip) < 2) error stop 'edge_transport: surface of a probe'
            ! Foot of the probe on the line through the middles of the strips.
            s = (mesh%s_lo(strip) + mesh%s_hi(strip))/2
            far = huge(1.0_dp); at = s(1); along = 0
            do k = 1, size(strip) - 1
                associate (a => mesh%strip_rz(:, strip(k)), z => mesh%strip_rz(:, strip(k + 1)))
                    d = dot_product(t%x([1, 3], p) - a, z - a)/sum((z - a)**2)
                    d = min(max(d, 0.0_dp), 1.0_dp)
                    slope = norm2(t%x([1, 3], p) - a - d*(z - a))
                    if (slope > far) cycle
                    far = slope; at = s(k) + d*(s(k + 1) - s(k)); along = (z - a)/norm2(z - a)
                end associate
            end do
            if (far > 0.02_dp) error stop 'edge_transport: probe not on its surface'
            call field%eval(t%x(:, p)*[1, 0, 1], b, status)
            sine = abs(b(1)*along(2) - b(3)*along(1))/norm2(b)
            call along_strip(s, flux(:, strip)/spread([(sum(mesh%area, mask=mesh%strip == &
                strip(k)), k=1, size(strip))], 1, 1 + nk), at, f, slope)
            associate (te => t%v(:, P_TE, p), ti => t%v(:, P_TI, p))
                t%v(:, P_NE, p) = sheath_density([f(1), slope*along, f(2:)]/sine, te, ti, qe, mass_kg)
            end associate
        end do
        call probe_write(path//'_probes.csv', names, t)
    end subroutine write_probes

    ! First guess from the nodes of an earlier run with the same fields, on any grid.
    ! Between two grids the fields get errors that drive large currents. The potential takes them
    ! up in the first steps, which are too short for the plasma to move.
    subroutine plasma_from(file, same)
        character(len=*), intent(in) :: file
        logical, intent(out) :: same
        character(len=512) :: line
        real(dp), allocatable :: old(:, :)
        real(dp) :: v(14), here(6, m%n)
        integer :: in, io, a
        allocate (old(14, 0))
        open (newunit=in, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'edge_transport: start_csv'
        read (in, '(a)', iostat=io) line
        do
            read (in, *, iostat=io) v
            if (io /= 0) exit
            old = reshape([old, v], [14, size(old, 2) + 1])
        end do
        close (in)
        if (size(old, 2) == 0 .or. any(old(9:11, :) <= 0) .or. (allocated(model%atoms) .and. &
            any(old(14, :) <= 0)) .or. (potential .and. all(abs(old(13, :)) <= 0))) &
            error stop 'edge_transport: start_csv lacks a field of this case'
        old(9:11, :) = log(old(9:11, :)); old(14, :) = log(max(old(14, :), tiny(1.0_dp)))
        call fa_from(m, old(:3, :), old(9:14, :), here, same)
        do a = 1, m%n
            flow%y(:4, a) = [here(2, a), here(3, a), here(1, a), here(4, a)*sqrt(qe*(exp(here(2, a)) + &
                exp(here(3, a)))/mass_kg)/speed]
            if (potential) flow%y(5, a) = here(5, a)/volt
            if (allocated(model%atoms)) flow%y(size(flow%y, 1), a) = here(6, a)
        end do
    end subroutine plasma_from

    ! Plasma without atoms and the atoms in it as first guess, from those in flow%y.
    subroutine first_atoms()
        type(flow_model_t) :: bare
        type(flow_state_t) :: first
        integer :: top
        top = size(flow%y, 1)
        bare = model
        deallocate (bare%atoms)
        first%y = flow%y(:top - 1, :)
        call flow_solve(m, bare, first, st, 1e-3_dp, max_iterations=500, verbose=.true.)
        if (st /= HEAT_OK) error stop 'edge_transport: flow without atoms'
        flow%y(:top - 1, :) = first%y
        flow%fuel = first%fuel
        call atoms_solve(m, model%atoms, mass_kg, speed, flow%y, first%wall(3, :), ok, tol=0.1_dp)
        if (.not. ok) error stop 'edge_transport: first atoms'
    end subroutine first_atoms

    subroutine setup_losses()
        integer :: status(5)
        if (len_trim(atom_files(1)) > 0) then
            allocate (model%atoms)
            associate (a => model%atoms)
                a%recycling = recycling; a%pump = pump; a%release = release_ev
                a%limit = atom_limit
                if (hollow) a%sink = model%behind
                status = ATOMIC_OK
                call atomic_read_adf11(trim(atom_files(1)), 1, a%ionisation, status(1))
                call atomic_read_adf11(trim(atom_files(2)), 1, a%recombination, status(2))
                call atomic_read_adf11(trim(atom_files(3)), 1, a%line, status(3))
                call atomic_read_adf11(trim(atom_files(4)), 1, a%continuum, status(4))
                call atomic_read_adf11(trim(atom_files(5)), 1, a%exchange, status(5))
            end associate
            if (any(status /= ATOMIC_OK)) error stop 'edge_transport: atom_files'
            if (hydrogen_file /= '') call setup_hydrogen()
            if (molecule_file /= '') call setup_molecules()
        end if
        if (radiator_share > 0 .or. impurity_radiates) then
            allocate (model%dirt)
            call cooling_species(radiator, model%dirt%species, st)
            if (st /= COOLING_OK) error stop 'edge_transport: radiator'
            allocate (model%dirt%share(m%n), source=merge(0.0_dp, radiator_share, &
                impurity_radiates))
            where (label%rho < radiator_rho) model%dirt%share = 0
            model%dirt%ne_tau = radiator_ne_tau
        end if
        if (carbon_wall) call setup_carbon()
        if (density_separatrix_m3 > 0) then
            model%gauge = density_gauge(m, label%rho, density_place_m)
            model%aim = log(density_separatrix_m3)
        end if
    end subroutine setup_losses

    subroutine setup_hydrogen()
        type(atomic_data_t) :: paid
        integer :: status(5)
        associate (a => model%atoms)
            call atomic_read_amjuel(trim(hydrogen_file), 'H.4', '2.1.5', a%ionisation, status(1))
            call atomic_read_amjuel(trim(hydrogen_file), 'H.4', '2.1.8', a%recombination, status(2))
            call atomic_read_amjuel(trim(hydrogen_file), 'H.10', '2.1.5', paid, status(3))
            call atomic_read_amjuel(trim(hydrogen_file), 'H.10', '2.1.8', a%continuum, status(4))
            call atomic_read_amjuel(trim(hydrogen_file), 'H.3', '3.1.8', beam, status(5))
            if (any(status /= ATOMIC_OK)) error stop 'edge_transport: hydrogen_file'
            ! 2.1.5 of H.10 is all that the electrons pay, the ionisation energy included.
            call atomic_remainder(a%line, paid, a%ionisation, qe*ionisation_ev, st)
            if (st /= ATOMIC_OK) error stop 'edge_transport: radiation of hydrogen_file'
        end associate
    end subroutine setup_hydrogen

    ! Names and the two energies of the fragments as in the published case of SOLPS-ITER
    ! [Carli 2026]. The rate of momentum loss stands for elastic collisions, isotropic here.
    !> Energies of ionisation [eV] from Kramida et al., NIST Atomic Spectra Database.
    subroutine setup_carbon()
        real(dp), parameter :: levels(6) = [11.26030_dp, 24.38332_dp, 47.8878_dp, 64.4939_dp, &
            392.087_dp, 489.99334_dp]
        character(1), parameter :: fuels(3) = ['H', 'D', 'T']
        integer :: k, status(6)
        if (atom_rounds < 1 .or. impurity_charge /= 6 .or. radiator_share > 0 .or. &
            impurity_radiates) error stop 'edge_transport: carbon_wall needs atom_rounds, '// &
            'impurity_charge = 6 and no other radiator'
        allocate (model%dirt)
        status = ATOMIC_OK
        associate (d => model%dirt)
            allocate (d%line(6), d%continuum(6), d%ionisation(6), d%recombination(6))
            allocate (d%n(0:6, m%n), source=0.0_dp)
            d%potential = levels
            do k = 1, 6
                call atomic_read_adf11(trim(impurity_files(1)), k, d%ionisation(k), status(1))
                call atomic_read_adf11(trim(impurity_files(2)), k, d%recombination(k), status(2))
                call atomic_read_adf11(trim(impurity_files(3)), k, d%line(k), status(3))
                call atomic_read_adf11(trim(impurity_files(4)), k, d%continuum(k), status(4))
                if (any(status /= ATOMIC_OK)) error stop 'edge_transport: impurity_files'
            end do
        end associate
        call bohdansky(sputter(1), fuels(min(max(nint(mass_kg/amu), 1), 3)), 'C', status(5))
        call bohdansky(sputter(2), 'C', 'C', status(6))
        if (any(status /= ATOMIC_OK)) error stop 'edge_transport: yields of carbon'
        allocate (carbon(0:6, m%n), carbon_lost(6, m%nlegs), source=0.0_dp)
    end subroutine setup_carbon

    subroutine setup_molecules()
        character(len=6), parameter :: electron(3) = [character(6) :: '2.2.9', '2.2.5g', '2.2.10'], &
            ion(3) = [character(6) :: '2.2.12', '2.2.11', '2.2.14']
        integer :: i, status(8)
        if (atom_rounds < 1) error stop 'edge_transport: molecule_file needs atom_rounds'
        allocate (mol)
        mol%wall_ev = 1.380649e-23_dp*wall_k/qe
        do i = 1, 3
            call atomic_read_amjuel(trim(molecule_file), 'H.4', trim(electron(i)), mol%electron(i), &
                status(i))
            call atomic_read_amjuel(trim(molecule_file), 'H.4', trim(ion(i)), mol%broken(i), &
                status(3 + i))
        end do
        call atomic_read_amjuel(trim(molecule_file), 'H.2', '3.2.3', mol%exchange, status(7))
        call atomic_read_amjuel(trim(molecule_file), 'H.3', '0.3D', mol%elastic, status(8))
        if (any(status /= ATOMIC_OK)) error stop 'edge_transport: molecule_file'
        model%atoms%molecule = mol%electron
        model%atoms%molecule_exchange = mol%exchange
    end subroutine setup_molecules

    ! Energy per atom [eV] of the atoms and molecules that the wall releases.
    real(dp) function released_ev()
        released_ev = release_ev
        if (allocated(mol)) released_ev = mol%wall_ev
    end function released_ev

    ! The share of the density that radiates like the element radiator as much as all charges
    ! of the trace, until the plasma no longer changes.
    subroutine radiating_impurity()
        real(dp), allocatable :: power(:), old(:, :), t(:), rate(:), a(:)
        integer :: round
        allocate (rate(m%n), a(m%n))
        do round = 1, 30
            old = flow%y
            state%y = flow%y(:2, :); model%ln_n = flow%y(3, :)
            call trace_of_impurity(power)
            t = exp(state%y(1, :))
            call cooling_rate_smooth(model%dirt%species, t, model%dirt%ne_tau, rate, a)
            model%dirt%share = power/(m%vol*exp(2*model%ln_n)*rate)
            call flow_solve(m, model, flow, st, tolerance, max_iterations=500)
            if (st /= HEAT_OK) error stop 'edge_transport: flow with impurity'
            print '(a, i3, 2es10.2)', ' impurity, change and radiation', round, &
                maxval(abs(flow%y - old)), sum(power)
            if (maxval(abs(flow%y - old)) < 1e-4_dp) return
        end do
        error stop 'edge_transport: impurity and plasma'
    end subroutine radiating_impurity

    subroutine clock(t)
        real(dp), intent(out) :: t
        integer(8) :: c, rate
        call system_clock(c, rate)
        t = real(c, dp)/rate
    end subroutine clock

    ! Mesh, radius, density, coefficients and heat.
    subroutine setup_nodes()
        type(fa_grid_t) :: grid
        real(dp) :: lo(2), hi(2)
        logical, allocatable :: yes(:)
        real(dp), allocatable :: wider(:)
        type(fa_mesh_t) :: whole
        integer :: status, s
        hollow = inner_at_m(1) > 0 .or. cells_file /= ''
        cut = any([inner_at_m(1), outer_at_m(1), private_at_m(1)] > 0)
        if (cells_file /= '' .and. (cut .or. field%periods /= 0)) error stop &
            'edge_transport: cells_file needs an axisymmetric field and has its own surfaces'
        if (hollow .and. .not. (inner_density_m3 > 0 .and. potential)) error stop &
            'edge_transport: an inner surface needs inner_density_m3 and potential'
        if (hollow .and. (neoclassical .or. ripple > 0 .or. density_separatrix_m3 > 0 .or. &
            (impurity_charge > 0 .and. .not. carbon_wall) .or. ion_markers > 0 .or. &
            probe_csv /= '')) &
            error stop 'edge_transport: an option does not go with inner_at_m'
        lo = [grid_r_m(1), grid_z_m(1)]; hi = [grid_r_m(2), grid_z_m(2)]
        if (lo(1) < 0) then
            lo = [minval(hypot(mesh%v(1, :, :), mesh%v(2, :, :))), minval(mesh%v(3, :, :))]
            hi = [maxval(hypot(mesh%v(1, :, :), mesh%v(2, :, :))), maxval(mesh%v(3, :, :))]
        end if
        grid%planes = planes; grid%substeps = substeps; grid%order = order
        grid%shortest = shortest_m
        call fa_boxes(grid, field, mesh, lo, hi, grid_nodes, axis, lmax_m, margin_m)
        call fa_build(m, field, mesh, grid, status)
        if (status /= FA_OK) error stop 'edge_transport: mesh'
        print '(a, 3i9)', ' nodes, planes, nodes with a stencil of lower order', m%n, &
            m%stored, m%reduced
        ! Across the field 1 m^2/s, along it fast enough for a constant value on a line.
        call label_build(label, m, field, mesh, 1.0_dp, 1e7_dp, exit_m_s, dphi, lmax_m, ok)
        if (.not. ok) error stop 'edge_transport: radius'
        if (cells_file /= '') then
            call setup_cells()
        else
            ! The far plasma is colder than the model allows and carries no heat.
            allocate (grid%keep(grid_nodes(1), grid_nodes(2), m%stored), source=.false.)
            yes = plasma_nodes(m, label, vacuum)
            if (particles_s > 0 .or. hollow) allocate (grid%open, source=grid%keep)
            if (cut) call cut_plasma(yes)
            do s = 1, m%stored
                do j = 1, grid_nodes(2)
                    do i = 1, grid_nodes(1)
                        if (m%id(i, j, s) == 0) cycle
                        grid%keep(i, j, s) = yes(m%id(i, j, s))
                        if (allocated(grid%open)) grid%open(i, j, s) = label%open(m%id(i, j, s))
                    end do
                end do
            end do
            whole = m
            call fa_build(m, field, mesh, grid, status)
            if (status /= FA_OK) error stop 'edge_transport: mesh'
            if (cut) then
                ! The radius is that in the whole plasma.
                call label_of_part(whole)
            else
                call label_build(label, m, field, mesh, 1.0_dp, 1e7_dp, exit_m_s, dphi, lmax_m, ok)
                if (.not. ok) error stop 'edge_transport: radius'
            end if
        end if
        print '(a, i9)', ' nodes with plasma', m%n
        model%mass(2) = mass_kg
        model%limit = flux_limit; model%length = abs(free_length_m); model%gamma = sheath
        model%decay = decay_m
        ! Trace ends next to the wall may have no length.
        model%free = max(free_path_length(label%reach(1, :), label%reach(2, :), label%open, &
            free_length_m), 0.1_dp)
        if (free_length_m < 0) model%free = 1e9_dp
        call heat_coulomb(model%heat_model_t, merge(coulomb_log, usual_log, coulomb_log > 0))
        if (.not. coulomb_log > 0) allocate (model%log_ratio(m%n), source=1.0_dp)
        if (stress_limit > 0) model%viscosity = 1.28_dp
        model%stress_limit = stress_limit; model%drift_stress = drift_stress
        select case (limit_form)
        case ('smooth'); model%limit_form = 0
        case ('harmonic'); model%limit_form = 1
        case default; error stop 'edge_transport: limit_form'
        end select
        if (.not. any(wall_density == [character(8) :: 'momentum', 'cell']) .or. &
            .not. any(flow_density == [character(8) :: 'mean', 'upstream'])) &
            error stop 'edge_transport: wall_density or flow_density'
        model%wall_momentum = wall_density == 'momentum'
        model%upstream_density = flow_density == 'upstream'
        ! The density that follows from the momentum at the plate knows only the speed there.
        if (.not. any(wall_speed == [character(8) :: 'plate', 'mean']) .or. &
            (wall_speed == 'mean' .and. wall_density /= 'cell')) error stop 'edge_transport: wall_speed'
        model%mean_speed = wall_speed == 'mean'
        if (.not. (flow_damping >= 0 .and. flow_damping <= 1)) error stop 'edge_transport: flow_damping'
        model%damping = flow_damping; model%centrifugal = centrifugal_drift
        model%limit_force = thermal_force_limited; model%cold_log = coulomb_log_cold
        if (.not. any(ion_impact == [character(10) :: 'angle', 'maxwellian']) .or. &
            .not. any(side_release == [character(10) :: 'atoms', 'reflected'])) &
            error stop 'edge_transport: ion_impact or side_release'
        if ((ion_impact == 'maxwellian' .or. side_release == 'reflected') .and. &
            reflection_files(1) == '') error stop &
            'edge_transport: ion_impact and side_release need reflection_files'
        if (side_files(1) /= '' .and. side_release /= 'reflected') error stop &
            'edge_transport: side_files need side_release'
        allocate (model%ln_n(m%n), model%chi(2, m%n), model%heat(2, m%n))
        do i = 1, m%n
            associate (x => label%rho(i))
                if (x < 1) then
                    model%ln_n(i) = log(density_edge_m3 + (density_axis_m3 - &
                        density_edge_m3)*(1 - x**2)**density_exponent)
                    model%chi(:, i) = chi_core_m2_s
                    model%heat(:, i) = m%vol(i)*exp(-(x/heat_width)**2)
                else
                    model%ln_n(i) = log(density_edge_m3*max(label%u(i)/label%edge, vacuum))
                    model%chi(:, i) = chi_edge_m2_s
                    model%heat(:, i) = 0
                end if
            end associate
        end do
        if (cut) call cut_model(whole)
        if (hollow) call hold_inner()
        if (exchange_rho > 0) model%coupled = merge(1.0_dp, 0.0_dp, label%rho > exchange_rho)
        model%d = merge(d_core_m2_s, d_edge_m2_s, label%rho < 1)
        if (flute_limit > 1) then
            if (m%stored /= 1) error stop 'edge_transport: flute_limit needs an axisymmetric field'
            if (ion_markers > 0) error stop 'edge_transport: ion_markers need a uniform diffusivity'
            wider = flute_factor(m, label%rho < 1, flute_limit)
            model%d = wider*model%d
            model%chi = spread(wider, 1, 2)*model%chi
        end if
        model%eta = viscosity_ratio*model%d
        model%push = 0*model%d
        model%source = m%vol*exp(-((label%rho - particle_rho)/particle_width)**2)
        model%source = model%source*particles_s/max(sum(model%source), tiny(1.0_dp))
        do s = 1, 2
            model%heat(s, :) = model%heat(s, :)*power_w(s)/sum(model%heat(s, :))
        end do
    end subroutine setup_nodes

    ! Mesh of the cells in cells_file with the radius of that in (R, Z). The innermost closed cells
    ! hold the state of the inner surface.
    subroutine setup_cells()
        type(fa_mesh_t) :: whole
        type(aligned_cells_t) :: cells
        integer, allocatable :: edge(:, :)
        real(dp), allocatable :: here(:, :)
        logical :: same
        call cells_read(cells_file, cells%corner, cells%cell, ok)
        if (.not. ok) error stop 'edge_transport: cells_file'
        whole = m
        call aligned_build(m, field, cells, st)
        if (st /= FA_OK) error stop 'edge_transport: the cells of cells_file make no mesh'
        m%grid%planes = planes; m%grid%substeps = substeps
        call aligned_onto(m, field, mesh, st)
        if (st /= FA_OK) error stop 'edge_transport: cells_file ends apart from the wall'
        allocate (here(4, m%n))
        call fa_from(m, whole%x, reshape([(label%rho(i), label%u(i), label%reach(:, i), &
            i=1, whole%n)], [4, whole%n]), here, same)
        label%open = aligned_open(m); label%u = here(2, :); label%reach = here(3:, :)
        call aligned_rims(m, cells, model%passing, model%core, edge, model%leak, outward, model%deep, &
            model%beside, model%share)
        if (.not. any(model%core) .or. all(model%core)) error stop &
            'edge_transport: cells_file needs closed cells around the inner surface and more'
        ! The fit mixes cells on both sides of the separatrix.
        label%rho = merge(max(here(1, :), 1 + 1e-6_dp), min(here(1, :), 1 - 1e-6_dp), label%open)
        inner_rho = maxval(label%rho, mask=model%core)
        label%rho = merge(label%rho, max(label%rho, inner_rho), model%core)
        model%leaks = side_leak
        model%behind = model%core
        model%gauge = merge(m%vol, 0.0_dp, model%core)/sum(m%vol, mask=model%core)
        call cells_quads(tiles, aligned_corners(cells), cells%cell, edge)
        print '(a, f8.3)', ' area of the outer boundary [m2]', sum(model%leak)
    end subroutine setup_cells

    ! Density and heat of the plasma with an inner surface.
    subroutine hold_inner()
        model%aim = log(inner_density_m3)
        model%ln_core = model%aim
        where (model%behind) model%ln_n = model%ln_core
        model%heat = spread(merge(m%vol, 0.0_dp, model%core), 1, 2)
    end subroutine hold_inner

    ! Nodes yes of the whole plasma that lie between the surfaces through inner_at_m, outer_at_m
    ! and private_at_m, and those behind the inner one that carry the flux to it.
    subroutine cut_plasma(yes)
        logical, intent(inout) :: yes(:)
        real(dp), allocatable :: psi(:), at(:)
        real(dp) :: slope, b(3), size1, sign1, centre(2), depth
        logical :: known(2), linked(m%n)
        integer :: a, s, before
        if (m%stored /= 1) error stop 'edge_transport: surfaces need an axisymmetric field'
        allocate (psi(m%n), at(3), beyond(grid_nodes(1), grid_nodes(2)))
        allocate (margin(m%n), held(m%n), behind(m%n), at_inner(m%n))
        allocate (above(m%n), source=0.0_dp)
        margin = 0; held = .false.; behind = .false.; at_inner = 0
        beyond = 0
        centre = m%x([1, 3], maxloc(label%u, 1))
        call flux_from(field, centre, m%x(1, :), m%x(3, :), psi, known(1))
        associate (r3 => [inner_at_m(1), outer_at_m(1), private_at_m(1)], &
                z3 => [inner_at_m(2), outer_at_m(2), private_at_m(2)])
            call flux_from(field, centre, merge(r3, centre(1), r3 > 0), merge(z3, centre(2), r3 > 0), &
                at, known(2))
            if (.not. all(known)) error stop 'edge_transport: surfaces outside of the field'
            ! It grows outwards.
            sign1 = sign(1.0_dp, sum(psi*merge(0, 1, label%open)))
            psi = sign1*psi; at = sign1*at
            do j = 1, grid_nodes(2)
                do i = 1, grid_nodes(1)
                    a = m%id(i, j, 1)
                    if (a == 0) cycle
                    if (r3(2) > 0) yes(a) = .true.
                    if (label%open(a)) then
                        if (r3(2) > 0 .and. psi(a) > at(2)) beyond(i, j) = BEYOND_OUTER
                        call field%eval([m%x(1, a), 0.0_dp, m%x(3, a)], b, s)
                        margin(a) = (at(2) - psi(a))/(m%x(1, a)*hypot(b(1), b(3)))
                        if (r3(3) > 0 .and. psi(a) < at(3)) beyond(i, j) = BEYOND_PRIVATE
                        if (r3(3) > 0) above(a) = (psi(a) - at(3))/(m%x(1, a)*hypot(b(1), b(3)))
                    else if (r3(1) > 0) then
                        call field%eval([m%x(1, a), 0.0_dp, m%x(3, a)], b, s)
                        slope = m%x(1, a)*hypot(b(1), b(3))
                        size1 = max(m%grid%r(2, 1) - m%grid%r(1, 1), m%grid%z(2, 1) - m%grid%z(1, 1))
                        ! Cells behind the surface. The interpolation from a node of the plasma
                        ! reaches none of those held, and theirs none of those left out.
                        depth = (at(1) - psi(a))/(slope*size1)
                        behind(a) = depth > 0; held(a) = depth > order/2 + 1
                        at_inner(a) = m%vol(a)*exp(-depth**2)
                        if (depth > 2*(order/2 + 1)) beyond(i, j) = BEYOND_INNER
                    end if
                    if (beyond(i, j) /= 0) yes(a) = .false.
                end do
            end do
        end associate
        if (hollow) then
            inner_rho = radius_at(psi, at(1))
            where (.not. yes) at_inner = 0
            at_inner = linear_mean(at_inner, psi - at(1))
        end if
        ! What lies between the surfaces elsewhere in the vessel has no plasma.
        linked = yes .and. .not. label%open
        do
            before = count(linked)
            do i = 1, m%nlinks
                do s = 2, 3
                    if (m%link(s, i) == 0) cycle
                    associate (pair => m%link([1, s], i))
                        if (any(linked(pair)) .and. all(yes(pair))) linked(pair) = .true.
                    end associate
                end do
            end do
            if (count(linked) == before) exit
        end do
        yes = linked
    end subroutine cut_plasma

    ! rho where the flux takes the value at, from the closed nodes around it.
    pure real(dp) function radius_at(psi, at)
        real(dp), intent(in) :: psi(:), at
        integer :: below, above
        below = maxloc(psi, 1, psi <= at .and. .not. label%open)
        above = minloc(psi, 1, psi > at .and. .not. label%open)
        radius_at = label%rho(below) + (label%rho(above) - label%rho(below))* &
            (at - psi(below))/(psi(above) - psi(below))
    end function radius_at

    subroutine label_of_part(whole)
        type(fa_mesh_t), intent(in) :: whole
        integer, allocatable :: of(:)
        allocate (of(m%n))
        do j = 1, size(m%id, 2)
            do i = 1, size(m%id, 1)
                if (m%id(i, j, 1) > 0) of(m%id(i, j, 1)) = whole%id(i, j, 1)
            end do
        end do
        label%u = label%u(of); label%rho = label%rho(of); label%open = label%open(of)
        label%reach = label%reach(:, of)
    end subroutine label_of_part

    subroutine cut_model(whole)
        type(fa_mesh_t), intent(in) :: whole
        real(dp) :: normal(2, size(m%id, 1), size(m%id, 2), 1), sign1, centre(2)
        real(dp), allocatable :: height(:)
        integer :: a
        if (hollow) then
            allocate (model%core(m%n), model%behind(m%n), model%gauge(m%n))
            do j = 1, size(m%id, 2)
                do i = 1, size(m%id, 1)
                    if (m%id(i, j, 1) == 0) cycle
                    a = whole%id(i, j, 1)
                    model%core(m%id(i, j, 1)) = held(a)
                    model%behind(m%id(i, j, 1)) = behind(a)
                    model%gauge(m%id(i, j, 1)) = at_inner(a)
                end do
            end do
        end if
        if (max(outer_at_m(1), private_at_m(1)) <= 0) return
        allocate (model%passing(size(m%past, 2)), source=0)
        do a = 1, size(m%past, 2)
            associate (i => m%past(1, a), j => m%past(2, a))
                if (min(i, j) < 1 .or. i > size(beyond, 1) .or. j > size(beyond, 2)) cycle
                if (beyond(i, j) == BEYOND_OUTER) model%passing(a) = 1
                if (beyond(i, j) == BEYOND_PRIVATE) model%passing(a) = 2
            end associate
        end do
        normal = 0; sign1 = 0
        ! The middle of the plasma, which may be hollow.
        centre = matmul(m%x([1, 3], :), m%vol*merge(0, 1, label%open))/ &
            sum(m%vol*merge(0, 1, label%open))
        do j = 1, size(m%id, 2)
            do i = 1, size(m%id, 1)
                a = whole%id(i, j, 1)
                if (a == 0) cycle
                normal(:, i, j, 1) = whole%b([3, 1], a)*[1, -1]/hypot(whole%b(1, a), whole%b(3, a))
                ! Outwards, as seen from the axis where the surfaces are closed.
                if (m%id(i, j, 1) == 0) cycle
                if (.not. label%open(m%id(i, j, 1))) sign1 = sign1 + &
                    dot_product(normal(:, i, j, 1), whole%x([1, 3], a) - centre)
            end do
        end do
        normal = sign(1.0_dp, sign1)*normal
        allocate (outward(2, m%n), model%deep(m%n), source=0.0_dp)
        do j = 1, size(m%id, 2)
            do i = 1, size(m%id, 1)
                if (m%id(i, j, 1) == 0) cycle
                outward(:, m%id(i, j, 1)) = normal(:, i, j, 1)
                model%deep(m%id(i, j, 1)) = max(margin(whole%id(i, j, 1)), 0.0_dp)
            end do
        end do
        ! The private surface lies on the other side of the plasma.
        height = model%deep
        do j = 1, size(m%id, 2)
            do i = 1, size(m%id, 1)
                a = m%id(i, j, 1)
                if (a == 0) cycle
                if (.not. any(m%rim(1, :) == a .and. model%passing == 2)) cycle
                outward(:, a) = -outward(:, a); height(a) = above(whole%id(i, j, 1))
            end do
        end do
        call fa_onto(m, outward, height, model%beside, model%share)
        if (.not. outer_at_m(1) > 0) return
        model%leak = max(fa_cut(m, reshape(beyond == BEYOND_OUTER, [shape(beyond), 1]), normal), &
            0.0_dp)
        model%leaks = side_leak
        print '(a, f8.3)', ' area of the outer boundary [m2]', sum(model%leak)
    end subroutine cut_model

    subroutine reduce()
        real(dp) :: f(knots), hat(m%n)
        integer :: s
        real(dp) :: top
        ! The outermost shells hold corners of the wall only.
        top = 1 + min(maxval(label%rho, mask=label%u > 1e-2_dp*label%edge) - 1, 0.5_dp)
        associate (from => minval(label%rho)*merge(1, 0, hollow))
            rho = [(from + (top - from)*(i - 1)/(knots - 1), i=1, knots)]
        end associate
        call radial_mesh(radial, m, label, rho)
        model1 = model
        deallocate (model1%ln_n, model1%chi, model1%heat, model1%free)
        if (allocated(model1%core)) deallocate (model1%core, model1%behind, model1%gauge)
        if (allocated(model1%leak)) deallocate (model1%leak)
        if (allocated(model1%passing)) deallocate (model1%passing, model1%beside, model1%share)
        if (allocated(model1%coupled)) model1%coupled = merge(1.0_dp, 0.0_dp, rho > exchange_rho)
        allocate (model1%free(knots), model1%ln_n(knots), model1%chi(2, knots), &
            model1%heat(2, knots))
        call shell_mean(label%rho, m%vol, exp(model%ln_n), rho, f)
        model1%ln_n = log(f)
        do s = 1, 2
            call shell_mean(label%rho, m%vol, model%chi(s, :), rho, model1%chi(s, :))
            hat = model%heat(s, :)/m%vol
            call shell_mean(label%rho, m%vol, hat, rho, f)
            model1%heat(s, :) = f*radial%vol
        end do
        hat = model%source/m%vol
        call shell_mean(label%rho, m%vol, hat, rho, f)
        model1%source = f*radial%vol
        call shell_mean(label%rho, m%vol, model%d, rho, f)
        call shell_mean(label%rho, m%vol, model%free, rho, model1%free)
        model1%d = f; model1%eta = viscosity_ratio*f; model1%push = 0*f
    end subroutine reduce

    subroutine header()
        write (csv, '(a)') '# code: MILCA edge_transport', '# code_revision: '//commit// &
            merge(' (dirty)', '        ', tree /= 'clean'), '# case_file: '//run%config_path, &
            '# case_id: '//trim(case_id)
    end subroutine header

    subroutine write_profiles()
        real(dp), allocatable :: w(:)
        real(dp) :: energy, energy1, power, err, core(2), sigma(2), between(4)
        integer :: s
        allocate (table(knots, 10), w(m%n))
        call shell_mean(label%rho, m%vol, exp(model%ln_n), rho, table(:, 1), table(:, 2))
        w = m%vol*exp(model%ln_n)
        do s = 1, 2
            call shell_mean(label%rho, w, exp(state%y(s, :)), rho, table(:, 4*s - 1), &
                table(:, 4*s))
            call shell_mean(label%rho, w, chi_error*exp(state%y(s, :))* &
                sqrt(sum(dy(s, :, :)**2, 2)), rho, table(:, 4*s + 1))
            table(:, 4*s + 2) = exp(state1%y(s, :))
        end do
        open (newunit=csv, file=path//'_profiles.csv', status='replace', action='write')
        call header()
        write (csv, '(a)') '# mean on the surface, spread on it, error from chi, and the '// &
            'result in one dimension'
        write (csv, '(a)') 'rho,n_m3,spread_n_m3,n_1d_m3,te_ev,spread_te_ev,err_te_ev,te_1d_ev,'// &
            'ti_ev,spread_ti_ev,err_ti_ev,ti_1d_ev'
        do i = 1, knots
            write (csv, '(g0,11(",",g0))') rho(i), table(i, 1:2), exp(model1%ln_n(i)), &
                table(i, 3:10)
        end do
        close (csv)

        energy = 1.5_dp*qe*sum(w*[(sum(exp(state%y(:, i) + [model%richer(1, i), &
            model%richer(2, i)])), i=1, m%n)], mask=label%rho < 1)
        energy1 = 1.5_dp*qe*sum(radial%vol*exp(model1%ln_n)*sum(exp(state1%y), 1)* &
            merge(1.0_dp, 0.0_dp, rho < 1))
        err = 0
        do s = 1, 2
            err = err + (chi_error*1.5_dp*qe*sum(w*sum(exp(state%y)*dy(:, :, s), 1), &
                mask=label%rho < 1))**2
        end do
        power = sum(power_w)
        open (newunit=csv, file=path//'_summary.csv', status='replace', action='write')
        call header()
        write (csv, '(a)') 'quantity,value,error'
        call row('nodes', real(m%n, dp), 0.0_dp)
        call row('planes_stored', real(m%stored, dp), 0.0_dp)
        call row('newton_steps', real(state%iterations, dp), 0.0_dp)
        call row('seconds_mesh_and_radius', seconds(2) - seconds(1), 0.0_dp)
        call row('seconds_solution_and_response', seconds(3) - seconds(2), 0.0_dp)
        call row('power_balance', state%defect/power, 0.0_dp)
        call row('volume_closed_m3', label%volume, 0.0_dp)
        call row('stored_energy_J', energy, sqrt(err))
        call row('stored_energy_1d_J', energy1, 0.0_dp)
        call row('confinement_time_s', energy/power, sqrt(err)/power)
        call row('confinement_time_1d_s', energy1/power, 0.0_dp)
        i = maxloc(label%u, 1)
        core = exp(state%y(:, i))
        sigma = chi_error*core*sqrt(sum(dy(:, i, :)**2, 2))
        call row('te_axis_ev', core(1), sigma(1))
        call row('ti_axis_ev', core(2), sigma(2))
        call row('te_axis_1d_ev', exp(state1%y(1, 1)), 0.0_dp)
        call row('ti_axis_1d_ev', exp(state1%y(2, 1)), 0.0_dp)
        call model%renew_log(state%y(1, :), model%ln_n)
        state%exchange = 0
        do i = 1, m%n
            between = m%vol(i)*model%to_ions(i, model%ln_n(i), state%y(1, i), state%y(2, i))
            state%exchange = state%exchange + between(1)
        end do
        call row('power_exchange_W', state%exchange, 0.0_dp)
        call row('power_W_side', sum(state%side), 0.0_dp)
        call row('power_W_ions_side', state%side(2), 0.0_dp)
        if ((cut .or. hollow) .and. allocated(flow%y)) then
            call row('inner_rho', inner_rho, 0.0_dp)
            call row('power_W_electrons_inner', flow%inner(1), 0.0_dp)
            call row('power_W_ions_inner', flow%inner(2), 0.0_dp)
            call row('ions_inner_s', flow%inner(3), 0.0_dp)
            call row('ions_side_s', flow%side(3), 0.0_dp)
            ! Drifts may bring more in through a surface than they take out, which are no atoms.
            call row('ions_entering_side_s', sum(leaked()) - flow%side(3), 0.0_dp)
        end if
        if (allocated(model%atoms)) then
            associate (a => exp(flow%y(size(flow%y, 1), :)))
                call row('particles_s', flow%fuel*particles_s, 0.0_dp)
                call row('particle_balance', flow%defect(2)/sum(flow%wall(3, :)), 0.0_dp)
                call row('ions_to_wall_s', sum(flow%wall(3, :)), 0.0_dp)
                call row('ionisation_s', flow%atoms(2), 0.0_dp)
                if (atom_rounds < 1) call row('atoms_pumped_s', flow%atoms(3), 0.0_dp)
                call row('atoms_in_vessel', sum(m%vol*a), 0.0_dp)
                call row('atoms_in_vessel_inside', sum(m%vol*a, mask=label%rho < 1), 0.0_dp)
                call row('radiation_W_hydrogen', flow%atoms(1), 0.0_dp)
                ! What the atoms had from the wall and what the plasma gave them.
                call row('power_W_atoms_to_wall', launched_w + flow%atoms(4), 0.0_dp)
            end associate
        end if
        if (allocated(model%dirt)) call row('radiation_W_impurity', flow%dirt, 0.0_dp)
        do j = 1, mesh%ntag
            call row('power_W_'//trim(tag_names(j)), sum(state%wall, &
                mask=spread(on_tag(j), 1, 2)), 0.0_dp)
        end do
    end subroutine write_profiles

    function on_tag(k) result(yes)
        integer, intent(in) :: k
        logical :: yes(m%nlegs)
        integer :: l
        yes = .false.
        do l = 1, m%nlegs
            if (m%tri(l) > 0) yes(l) = mesh%tag(m%tri(l)) == k
        end do
    end function on_tag

    subroutine row(name, value, error)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, error
        write (csv, '(a,2(",",g0))') name, value, error
    end subroutine row

    subroutine write_nodes()
        real(dp) :: mach, phi, neutral
        integer :: a, out
        open (newunit=out, file=path//'_nodes.csv', status='replace', action='write')
        write (out, '(a)') 'r_m,phi_rad,z_m,volume_m3,rho,open,reach_minus_m,reach_plus_m,'// &
            'n_m3,te_ev,ti_ev,mach,potential_v,atoms_m3'
        do a = 1, m%n
            mach = 0; phi = 0; neutral = 0
            if (allocated(model%atoms)) neutral = exp(flow%y(size(flow%y, 1), a))
            if (allocated(flow%y)) mach = flow%y(4, a)*speed/sqrt(qe*sum(exp(state%y(:, a)))/ &
                mass_kg)
            if (potential) phi = volt*flow%y(5, a)
            write (out, '(5(es14.6,","),i0,8(",",es14.6))') m%x(:, a), m%vol(a), &
                label%rho(a), merge(1, 0, label%open(a)), label%reach(:, a), &
                exp(model%ln_n(a)), exp(state%y(:, a)), mach, phi, neutral
        end do
        close (out)
    end subroutine write_nodes

    ! Density n of every charge, ions into the wall per leg and radiation of each node [W].
    ! With source, ions of charge 1 made at each node [1/s], and atoms of the fuel [m^-3] those of
    ! the wall. momentum is that of charge_states_solve.
    subroutine trace_of_impurity(power, n, wall, lost, source, atoms, momentum)
        real(dp), allocatable, intent(out) :: power(:)
        real(dp), allocatable, intent(out), optional :: n(:, :), wall(:, :)
        real(dp), intent(out), optional :: lost
        real(dp), intent(in), optional :: source(:), atoms(:)
        real(dp), intent(out), optional :: momentum(:, :)
        type(impurity_t) :: imp
        real(dp), allocatable :: n1(:, :), wall1(:, :), rate(:)
        real(dp) :: leak(4, 3), carried
        integer :: k, f
        imp%mass = impurity_mass_u; imp%ion = mass_kg/1.66053906892e-27_dp
        imp%coulomb_log = merge(coulomb_log, usual_log, coulomb_log > 0); imp%length = model%free
        if (allocated(model%log_ratio)) imp%log_ratio = model%log_ratio
        imp%decay = decay_m
        imp%d = model%d; imp%closed = .not. label%open
        if (allocated(model%core)) imp%core = model%core
        imp%source = m%vol*exp(-((label%rho - impurity_rho)/particle_width)**2)
        imp%source = imp%source*impurity_s/sum(imp%source)
        if (present(source)) imp%source = source
        if (present(source)) then
            imp%rich = model%rich(1, :)
            imp%sound = [(sqrt(qe*sum(exp(flow%y(:2, k) + model%rich(:, k)))/ &
                model%ion_mass(k)), k=1, m%n)]
            if (allocated(model%leak)) then
                ! It thins out towards the boundary like the fuel.
                allocate (imp%leak(m%n))
                do k = 1, m%n
                    leak = flow_leak(model, k, flow%y(:, k))
                    imp%leak(k) = leak(1, 1)/(imp%sound(k)*exp(flow%y(3, k)))
                end do
            end if
        end if
        if (present(source) .and. potential .and. drifts > 0) then
            imp%drift = spread(drifts, 1, m%n)
            if (allocated(model%drifting)) imp%drift = drifts*model%drifting
            if (allocated(model%passing)) then
                imp%passing = model%passing; imp%beside = model%beside; imp%share = model%share
            end if
        end if
        allocate (imp%ionisation(impurity_charge - 1, m%n), source=0.0_dp)
        allocate (imp%recombination(impurity_charge - 1, m%n), source=0.0_dp)
        allocate (n1(impurity_charge, m%n), wall1(impurity_charge, m%nlegs), rate(m%n))
        allocate (power(m%n), source=0.0_dp)
        do k = 1, impurity_charge - 1
            ! Block k + 1 holds the ionisation of charge k and the recombination of k + 1.
            call coefficient(impurity_files(1), k + 1, imp%ionisation(k, :))
            call coefficient(impurity_files(2), k + 1, imp%recombination(k, :))
            if (.not. present(source)) cycle
            ! The rates count per ion of the fuel.
            imp%ionisation(k, :) = imp%ionisation(k, :)*exp(model%rich(1, :))
            imp%recombination(k, :) = imp%recombination(k, :)*exp(model%rich(1, :))
            if (impurity_files(5) == '') cycle
            call coefficient(impurity_files(5), k + 1, rate)
            imp%recombination(k, :) = imp%recombination(k, :) + rate*atoms*exp(-model%ln_n)
        end do
        imp%inertia = carbon_inertia; imp%mutual = carbon_friction
        if ((carbon_inertia .or. carbon_friction) .and. .not. allocated(last_flight)) &
            allocate (last_flight(2, impurity_charge, m%n), source=0.0_dp)
        if (present(source) .and. allocated(last_charges)) then
            call charge_states_solve(m, imp, flow%y(:merge(5, 4, potential), :), n1, wall1, ok, &
                last_charges, carbon_factors, carried, momentum, last_flight)
        else
            call charge_states_solve(m, imp, flow%y(:merge(5, 4, potential), :), n1, wall1, ok, &
                kept=carbon_factors, carried=carried, momentum=momentum, flight=last_flight)
        end if
        if (present(source)) last_charges = n1
        if (.not. ok) error stop 'edge_transport: impurity'
        do f = 3, 4
            if (len_trim(impurity_files(f)) == 0) cycle
            do k = 1, impurity_charge
                ! Lines of charge k are in block k + 1, recombination of charge k in block k.
                if (f == 3 .and. k == impurity_charge) cycle
                call coefficient(impurity_files(f), k + 4 - f, rate)
                power = power + rate*exp(model%ln_n)*n1(k, :)*m%vol
            end do
        end do
        if (present(lost)) lost = carried
        if (present(lost) .and. decay_m > 0) lost = sum(matmul(n1, m%side*imp%d))/decay_m
        if (present(lost) .and. allocated(imp%leak)) lost = lost + &
            sum(matmul(n1, imp%leak*imp%sound))
        if (present(n)) call move_alloc(n1, n)
        if (present(wall)) call move_alloc(wall1, wall)
    end subroutine trace_of_impurity

    ! Density of every charge as mean on the surfaces, content, radiation and where the
    ! impurity leaves.
    subroutine write_impurity()
        real(dp), allocatable :: n(:, :), wall(:, :), power(:), mean(:, :)
        real(dp) :: inside, lost
        integer :: k, out
        allocate (mean(knots, impurity_charge))
        call trace_of_impurity(power, n, wall, lost)
        do k = 1, impurity_charge
            call shell_mean(label%rho, m%vol, n(k, :), rho, mean(:, k))
        end do
        open (newunit=out, file=path//'_impurity.csv', status='replace', action='write')
        write (out, '(a,*(",n",i0,"_m3"))') 'rho', [(k, k=1, impurity_charge)]
        do i = 1, knots
            write (out, '(g0,*(",",g0))') rho(i), mean(i, :)
        end do
        close (out)
        inside = sum(spread(m%vol, 1, impurity_charge)*n, mask=spread(label%rho < 1, 1, &
            impurity_charge))
        call row('impurity_content', sum(matmul(n, m%vol)), 0.0_dp)
        call row('impurity_content_inside', inside, 0.0_dp)
        call row('impurity_confinement_s', inside/impurity_s, 0.0_dp)
        call row('impurity_radiation_W', sum(power), 0.0_dp)
        call row('impurity_radiation_W_inside', sum(power, mask=label%rho < 1), 0.0_dp)
        call row('impurity_balance', (sum(wall) + lost)/impurity_s - 1, 0.0_dp)
        call row('impurity_share_side', lost/impurity_s, 0.0_dp)
        do j = 1, mesh%ntag
            call row('impurity_share_'//trim(tag_names(j)), sum(wall, mask=spread( &
                m%tri > 0 .and. mesh%tag(max(m%tri, 1)) == j, 1, impurity_charge))/impurity_s, &
                0.0_dp)
        end do
    end subroutine write_impurity

    ! The tables end at temperatures and densities where the values hardly matter.
    subroutine coefficient(file, block, value)
        character(*), intent(in) :: file
        integer, intent(in) :: block
        real(dp), intent(out) :: value(:)
        type(atomic_data_t) :: data
        real(dp) :: te, ne, unused(2)
        integer :: a, status
        call atomic_read_adf11(trim(file), block, data, status)
        if (status /= ATOMIC_OK) error stop 'edge_transport: impurity_files'
        do a = 1, m%n
            associate (p => data%provenance)
                te = min(max(exp(state%y(1, a)), p%x_range(1)), p%x_range(2))
                ne = exp(model%ln_n(a) + model%richer(1, a))
                ne = min(max(ne, p%second_range(1)), p%second_range(2))
            end associate
            call atomic_eval(data, te, ne, value(a), unused(1), unused(2), status)
            if (status /= ATOMIC_OK) error stop 'edge_transport: atomic rate'
        end do
    end subroutine coefficient

    ! Plasma with the sources of the particles, in rounds of both. The mean with the rounds
    ! before halves their noise and ends a cycle of the two.
    subroutine kinetic_atoms()
        type(mc_result_t) :: res(3)
        real(dp), allocatable :: tally(:, :), old(:, :)
        real(dp) :: match, made
        integer :: round, k
        logical :: long
        type(flow_work_t) :: work
        if (rounds_done == 0) then
            allocate (model%extra(4, m%n), model%more_atoms(m%n), source=0.0_dp)
            if (allocated(mol)) allocate (model%broken(4, m%n), source=0.0_dp)
        end if
        ! The fluid drops out of the result. Without the limit of its flux it is linear, while
        ! with it Newton may cycle in a thin plasma. The heat it then moves is many times the
        ! heating, so only its ions stay.
        model%atoms%limit = 1e9_dp; model%atoms%carries = .false.
        if (rounds_done == 0) then
            call atoms_solve(m, model%atoms, mass_kg, speed, flow%y, flow%wall(3, :), ok, &
                tol=1e-6_dp)
            if (.not. ok) error stop 'edge_transport: atoms without a limit'
        end if
        do round = rounds_done + 1, atom_rounds
            call atoms_follow(round, tally, res)
            made = sum(tally([CELL_IONISED, CELL_BORN], :))
            print '(a, i3, 2es10.2)', ' round, atoms, share made ions inside', round, &
                sum(tally(CELL_NUMBER, :)), &
                sum(sum(tally([CELL_IONISED, CELL_BORN], :), 1), mask=label%rho < 1)/made
            ! Means of the particles over the rounds, with as many atoms as are born now. The
            ! fluid to compare them with is that of this plasma, or ions would be made or lost.
            tally = tally/made
            if (round == 1) mean_tally = tally
            mean_tally = (mean_tally + tally)/2
            if (carbon_wall) call carbon_of_wall(round, res(1)%tri + res(2)%tri + res(3)%tri, &
                made*mean_tally(CELL_NUMBER, :)/m%vol)
            if (allocated(mol)) then
                call atoms_correction(m, model%atoms, mass_kg, speed, flow%y, flow%wall(3, :), &
                    made*mean_tally, model%more_atoms, model%extra, match, model%broken)
            else
                call atoms_correction(m, model%atoms, mass_kg, speed, flow%y, flow%wall(3, :), &
                    made*mean_tally, model%more_atoms, model%extra, match)
            end if
            model%held = flow%y([3, 2, size(flow%y, 1), 4], :)
            old = flow%y
            ! An error of an early round halves in every later one. Once a round hardly moves the
            ! plasma it starts from its steady state, for which the factors of the last round still
            ! serve. Steps in time would need new ones, and again at their end.
            long = moved < 0.05_dp
            call flow_solve(m, model, flow, st, merge(max(tolerance, 1e-3_dp), tolerance, &
                round <= atom_rounds - 5), max_iterations=500, verbose=.true., begun=.true., &
                first_step=merge(1e4_dp, 1e-4_dp, long), kept=work)
            if (st /= HEAT_OK) error stop 'edge_transport: flow with particles'
            if (hollow) print '(a, 2es11.3)', ' ions in and atoms absorbed at the inner boundary', &
                flow%inner(3), sum([(res(k)%ends(1, MC_CORE), k=1, 3)])
            moved = maxval(abs(flow%y(:4, :) - old(:4, :)))
            print '(a, i3, 2es10.2)', ' atoms as particles, change', round, moved, &
                sqrt(sum(m%vol*(flow%y(3, :) - old(3, :))**2)/sum(m%vol))
            rounds_done = round
            if (moved < rounds_settled) last_round = min(last_round, round + 5)
            atom_rounds = min(atom_rounds, last_round)
            call pass_rounds(writing=.true.)
            if (round >= atom_rounds) exit
        end do
    end subroutine kinetic_atoms

    ! Writes or reads all that one round leaves to the next one.
    subroutine pass_rounds(writing)
        logical, intent(in) :: writing
        type(state_file_t) :: f
        real(dp), allocatable :: place(:, :)
        real(dp) :: balance(10)
        call f%open(path//'_rounds.dat', writing)
        call f%pass(rounds_done)
        place = m%x
        call f%pass(place)
        ok = f%ok
        if (ok) ok = size(place) == size(m%x)
        if (ok) ok = all(abs(place - m%x) < 1e-9_dp)
        if (.not. ok) error stop 'edge_transport: rounds of another mesh'
        call f%pass(flow%y); call f%pass(flow%wall); call f%pass(flow%plate)
        call f%pass(mean_tally)
        call f%pass(model%extra); call f%pass(model%broken); call f%pass(model%held)
        call f%pass(model%heat); call f%pass(model%rich); call f%pass(model%mixed)
        call f%pass(carbon); call f%pass(carbon_lost); call f%pass(last_charges)
        if (carbon_wall .and. .not. writing) model%dirt%n = carbon
        call f%pass(model%more_atoms); call f%pass(model%heavy); call f%pass(model%push)
        call f%pass(model%drag)
        call f%pass(heat_alone); call f%pass(push_alone)
        call f%pass(model%atoms%electrons)
        call f%pass_fixed(carbon_from)
        balance = [flow%fuel, flow%side, flow%defect, flow%change, flow%inner]
        call f%pass_fixed(balance)
        call f%pass_fixed(flow%atoms)
        flow%fuel = balance(1); flow%side = balance(2:4); flow%defect = balance(5:6)
        flow%change = balance(7); flow%inner = balance(8:10)
        balance(:3) = [flow%dirt, moved, real(last_round, dp)]
        call f%pass_fixed(balance(:3))
        flow%dirt = balance(1); moved = balance(2)
        if (rounds_settled > 0) last_round = nint(balance(3))
        atom_rounds = min(atom_rounds, last_round)
        call f%pass(flow%iterations)
        call f%close()
        if (.not. f%ok) error stop 'edge_transport: file of the rounds'
    end subroutine pass_rounds

    ! Atoms from the ions that reach the wall, res(1), that recombine, res(2), and that leave
    ! through the outer boundary, res(3), on their way
    ! until they are ionised, and per node their number, ions made, momentum and energy given to
    ! the plasma. A cell without a node counts for the nearest one.
    subroutine atoms_follow(seed, tally, res)
        integer, intent(in) :: seed
        real(dp), allocatable, intent(out) :: tally(:, :)
        type(mc_result_t), intent(out) :: res(3)
        type(edge_bg3d_t), target :: bg, electrons
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: atom
        type(mc_recycling_source_t) :: source, beside
        type(mc_point_source_t) :: born
        type(mc_control_t) :: control
        type(edge_cells_t) :: cells
        real(dp), allocatable :: arrive(:, :)
        integer :: a, l
        call atoms_in_plasma(bg, electrons, space, plasma, control, cells, seed)
        atom%mass = mass_kg; atom%recycling = 1 - pump; atom%release_energy = release_ev
        atom%recycling_of_all = pump_of_all
        if (allocated(mol)) then
            allocate (atom%molecules, source=mol)
            source%wall_ev = mol%wall_ev
        end if
        allocate (atom%exchange_data)
        atom%rates%kind = RATES_DATA
        allocate (atom%rates%ionisation_data(0:0), atom%rates%recombination_data(1:1))
        atom%rates%ionisation_data(0) = model%atoms%ionisation
        atom%exchange_data = model%atoms%exchange
        if (hydrogen_file /= '') atom%exchange_data = beam
        allocate (arrive(3, mesh%ntri), source%side(mesh%ntri), source%cdf(mesh%ntri), &
            source%fast(mesh%ntri), source%e_fast(mesh%ntri), source=0.0_dp)
        atom%wall = [(wall_of_atoms(reflection_files), l=1, mesh%ntag)]
        call wall_load(m, ions_bounce(atom%wall(1)), field, mesh, 5, arrive)
        if (carbon_wall) then
            do l = 1, mesh%ntag
                call carbon_surface(atom%wall(l), 1)
            end do
        end if
        do l = 1, mesh%ntri
            source%cdf(l) = arrive(1, l)
            if (l > 1) source%cdf(l) = source%cdf(l) + source%cdf(l - 1)
            if (arrive(2, l) > 0) then
                source%fast(l) = min(arrive(2, l)/(recycling*arrive(1, l)), 1.0_dp)
                source%e_fast(l) = arrive(3, l)/arrive(2, l)
            end if
            source%side(l) = merge(1, -1, mesh_inside(mesh, sum(mesh%v(:, :, l), 2)/3 + &
                1e-4_dp*mesh%normal(:, l)))
        end do
        source%cdf = source%cdf/source%cdf(mesh%ntri)
        source%rate = recycling*sum(flow%wall(3, :)); source%e_slow = release_ev
        if (ion_impact == 'maxwellian') call ions_at_wall(source, atom%wall(1))
        allocate (born%x(3, m%n), born%cdf(m%n))
        call atoms_recombined(m, model%atoms, flow%y, born%cdf)
        if (hollow) where (model%behind) born%cdf = 0
        if (allocated(model%passing) .and. side_release == 'atoms') born%cdf = born%cdf + &
            recycling*leaked()
        do a = 1, m%n
            born%x(:, a) = [m%x(1, a)*cos(m%x(2, a)), m%x(1, a)*sin(m%x(2, a)), m%x(3, a)]
        end do
        born%rate = sum(born%cdf)
        born%cdf = [(sum(born%cdf(:a)), a=1, m%n)]/born%rate
        call mc_run(space, plasma, atom, source, control, res(1), cells)
        control%markers = max(control%markers/10, 2)
        call mc_run(space, plasma, atom, born, control, res(2), cells)
        if (any(res(:2)%status /= MC_OK)) error stop &
            'edge_transport: particles of the atoms'
        tally = at_nodes(cells, res(1)%cell) + at_nodes(cells, res(2)%cell)
        allocate (res(3)%tri, source=0*res(1)%tri)
        if (.not. allocated(model%passing) .or. side_release == 'atoms') return
        allocate (beside%inward(3, m%n), beside%impact)
        beside%impact%t = exp(flow%y(2, :))
        beside%cdf = recycling*leaked(beside%impact%t)
        beside%rate = sum(beside%cdf)
        if (.not. beside%rate > 0) return
        beside%cdf = [(sum(beside%cdf(:a)), a=1, m%n)]/beside%rate
        beside%x = born%x; beside%e_slow = release_ev; beside%wall_ev = source%wall_ev
        do a = 1, m%n
            beside%inward(:, a) = -[outward(1, a)*cos(m%x(2, a)), outward(1, a)*sin(m%x(2, a)), &
                outward(2, a)]
        end do
        beside%impact%wall = atom%wall(1); beside%impact%recycling = recycling
        if (side_files(1) /= '') beside%impact%wall = wall_of_atoms(side_files)
        allocate (beside%impact%drift(3, m%n), beside%impact%sheath(m%n), source=0.0_dp)
        deallocate (res(3)%tri)
        call mc_run(space, plasma, atom, beside, control, res(3), cells)
        if (res(3)%status /= MC_OK) error stop 'edge_transport: particles from the side'
        tally = tally + at_nodes(cells, res(3)%cell)
    end subroutine atoms_follow

    ! The ions of the fuel that the source of atoms at the wall reflects.
    subroutine ions_at_wall(source, wall)
        type(mc_recycling_source_t), intent(inout) :: source
        type(imp_wall_t), intent(in) :: wall
        real(dp) :: ions(6, m%nlegs), arrive(6, mesh%ntri), t(2), c
        integer :: l, a
        ions = 0
        do l = 1, m%nlegs
            if (.not. flow%wall(3, l) > 0) cycle
            a = m%from(l)
            t = flow%plate(:2, l)
            c = sqrt(qe*sum(t*[exp(model%richer(1, a)), exp(model%richer(2, a))])/ &
                model%ion_mass(a))
            ions(:, l) = flow%wall(3, l)*[1.0_dp, t(2), c*fa_toward(m, l), &
                flow%plate(3, l)]
        end do
        call wall_load(m, ions, field, mesh, 5, arrive)
        arrive(2:, :) = arrive(2:, :)/spread(max(arrive(1, :), tiny(1.0_dp)), 1, 5)
        allocate (source%impact)
        source%impact%wall = wall; source%impact%recycling = recycling
        source%impact%t = arrive(2, :); source%impact%drift = arrive(3:5, :)
        source%impact%sheath = max(arrive(6, :), 0.0_dp)
    end subroutine ions_at_wall

    ! What atoms that are followed until they are ionised need of this plasma.
    subroutine atoms_in_plasma(bg, electrons, space, plasma, control, cells, seed)
        type(edge_bg3d_t), target, intent(out) :: bg, electrons
        type(orbit_space_t), intent(out) :: space
        type(mc_plasma_t), intent(out) :: plasma
        type(mc_control_t), intent(out) :: control
        type(edge_cells_t), intent(out) :: cells
        integer, intent(in) :: seed
        real(dp) :: r(grid_nodes(1)), z(grid_nodes(2)), dr, dz
        integer :: nk
        if (cells_file /= '') then
            call plasma_in_cells(bg, 2)
            call plasma_in_cells(electrons, 1)
            cells = tiles
            dr = thickness()
        else
            call plasma_on_grid(bg, 2, r, z, dr, dz, nk)
            call plasma_on_grid(electrons, 1, r, z, dr, dz, nk)
            call cells_build(cells, [r(1) - dr/2, r(size(r)) + dr/2], [z(1) - dz/2, &
                z(size(z)) + dz/2], size(r), size(z), merge(1, nk*max(field%periods, 1), nk > m%stored))
            if (cut) cells%empty = reshape(spread(beyond == BEYOND_OUTER .or. &
                beyond == BEYOND_PRIVATE, 2, cells%planes), [cells%n])
        end if
        space%field => field; space%mesh => mesh; space%bg => bg
        plasma%bg => bg; plasma%electrons => electrons
        plasma%mass = [mass_kg]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        control%markers = atom_markers
        if (early_markers > 0 .and. mod(seed, 1000) <= atom_rounds - 5) control%markers = early_markers
        control%until_ionised = .true.; control%t_max = 1
        control%dt_factor = 1; control%step_length = dr; control%seed = seed
        if (hollow) control%core_depth = 1 - inner_rho
    end subroutine atoms_in_plasma

    ! The state of the cell that holds a particle, without a mean over the separatrix. Particles end
    ! in the innermost cells.
    subroutine plasma_in_cells(bg, species)
        type(edge_bg3d_t), intent(out) :: bg
        integer, intent(in) :: species
        real(dp) :: values(BG_NF, m%n), rest(BG_NF, 2)
        values = 0; rest = 0
        values(BG_N, :) = exp(flow%y(3, :))
        if (species == 1) values(BG_N, :) = values(BG_N, :)*[(exp(model%richer(1, i)), i=1, m%n)]
        values(BG_T, :) = qe*exp(flow%y(species, :))
        values(BG_U, :) = speed*flow%y(4, :)
        values(BG_PHI, :) = volt*flow%y(5, :)
        values(BG_RHO, :) = merge(-1.0_dp, label%rho - 1, model%behind)
        rest(BG_N, 1) = inner_density_m3
        rest(BG_T, :) = qe; rest(BG_RHO, 1) = -1; rest(BG_RHO, 2) = 1
        call bg3d_cells(bg, tiles, values, rest, st)
        if (st /= 0) error stop 'edge_transport: plasma of the particles'
    end subroutine plasma_in_cells

    ! Mean width [m] of the cells across the surfaces, weighted by their number.
    real(dp) function thickness()
        integer :: a
        thickness = 0
        do a = 1, m%n
            associate (p => tiles%corner(:, tiles%quad(:, a)))
                thickness = thickness + m%vol(a)/(pi*m%x(1, a)*(norm2(p(:, 2) - p(:, 1)) + &
                    norm2(p(:, 4) - p(:, 3))))/m%n
            end associate
        end do
    end function thickness

    ! Sums of the cells next to each node. Atoms end at the inner boundary, so what they do in a cell
    ! across it belongs to the nodes of the plasma.
    function at_nodes(cells, cell) result(tally)
        type(edge_cells_t), intent(in) :: cells
        real(dp), intent(in) :: cell(:, :)
        real(dp) :: tally(size(cell, 1), m%n), x(3), turn
        integer, parameter :: in_cell(4) = [CELL_NUMBER, CELL_MOLECULES, CELL_ENERGY, &
            CELL_ENERGY_MOLECULES]
        integer :: k, l
        logical :: plasma(m%n)
        plasma = .true.
        if (hollow) plasma = .not. model%behind
        tally = 0
        turn = 2*pi/max(field%periods, 1)
        do l = 1, cells%n
            if (.not. any(abs(cell(:, l)) > 0)) cycle
            if (allocated(cells%quad)) then
                if (plasma(l)) then
                    tally(:, l) = tally(:, l) + cell(:, l)
                    cycle
                end if
            end if
            x = cell_centre(cells, l)
            x = [hypot(x(1), x(2)), modulo(atan2(x(2), x(1)), turn), x(3)]
            k = minloc((m%x(1, :) - x(1))**2 + (m%x(3, :) - x(3))**2 + merge(0.0_dp, &
                (x(1)*(modulo(m%x(2, :) - x(2) + turn/2, turn) - turn/2))**2, m%stored == 1), 1, plasma)
            tally(:, k) = tally(:, k) + cell(:, l)
            ! Atoms in the vacuum meet no plasma. Only an event just across the surface counts.
            if (.not. allocated(cells%empty)) cycle
            if (cells%empty(l)) tally(in_cell, k) = tally(in_cell, k) - cell(in_cell, l)
        end do
    end function at_nodes

    ! Sputtering of a wall of carbon by the fuel, 1, whose atoms leave in a run of their own, or by
    ! carbon, 2, which never comes back.
    subroutine carbon_surface(wall, by)
        type(imp_wall_t), intent(inout) :: wall
        integer, intent(in) :: by
        wall%yield = WALL_DATA_SET; wall%y_data = sputter(by); wall%self = by == 2
        wall%m_wall = carbon_u; wall%e_bind = carbon_bond_ev
    end subroutine carbon_surface

    ! Carbon that the wall gives to this plasma, hits(:, t) of the atoms of the fuel on each
    ! triangle, and with the density atoms of those: atoms until they are ionised, ions of every
    ! charge, and what both change for the fuel. Means with the rounds before.
    subroutine carbon_of_wall(round, hits, atoms)
        integer, intent(in) :: round
        real(dp), intent(in) :: hits(:, :), atoms(:)
        type(edge_bg3d_t), target :: bg, electrons
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: atom
        type(mc_wall_source_t) :: source
        type(mc_control_t) :: control
        type(edge_cells_t) :: cells
        type(mc_result_t) :: res
        real(dp), allocatable :: power(:), n(:, :), lost(:, :), new(:, :)
        real(dp) :: legs(5, m%nlegs), arrive(5, mesh%ntri), tally(CELL_N, m%n), share, side, &
            momentum(3, m%n)
        integer :: a, k, l, t, nt
        call carbon_released(legs)
        call wall_load(m, legs, field, mesh, 5, arrive)
        arrive = arrive*sum(legs(:3, :))/sum(arrive(:3, :))
        nt = mesh%ntri
        ! Released by the chemical reaction and sputtered by ions of the fuel, ions of carbon and
        ! atoms of the fuel.
        allocate (source%cdf(4*nt), source%side(4*nt), source%emax(4*nt))
        source%emax(:nt) = 0
        source%cdf = [arrive(1, :), arrive(2, :), arrive(3, :), hits(TRI_YIELD, :)]
        source%emax(nt + 1:) = [arrive(4, :), arrive(5, :), hits(TRI_BOUND, :)]/ &
            max(source%cdf(nt + 1:), tiny(1.0_dp))
        ! Ions at the threshold release atoms of next to no energy.
        source%emax(nt + 1:) = max(source%emax(nt + 1:), 1e-3_dp)
        do t = 1, nt
            source%side(t::nt) = merge(1, -1, mesh_inside(mesh, sum(mesh%v(:, :, t), 2)/3 + &
                1e-4_dp*mesh%normal(:, t)))
        end do
        source%rate = sum(source%cdf)
        do k = 2, 4*nt
            source%cdf(k) = source%cdf(k) + source%cdf(k - 1)
        end do
        source%cdf = source%cdf/source%cdf(4*nt)
        source%e_bind = carbon_bond_ev; source%wall_ev = wall_k*8.617333262e-5_dp
        call atoms_in_plasma(bg, electrons, space, plasma, control, cells, 1000 + round)
        atom%mass = carbon_u*amu; atom%nuclear = 6
        atom%rates%kind = RATES_DATA
        allocate (atom%rates%ionisation_data(0:0), atom%rates%recombination_data(1:1))
        atom%rates%ionisation_data(0) = model%dirt%ionisation(1)
        allocate (atom%wall(mesh%ntag))
        do l = 1, mesh%ntag
            call carbon_surface(atom%wall(l), 2)
        end do
        call mc_run(space, plasma, atom, source, control, res, cells)
        if (res%status /= MC_OK) error stop 'edge_transport: atoms of carbon'
        tally = at_nodes(cells, res%cell)
        if (.not. allocated(model%rich)) then
            allocate (model%rich(2, m%n), source=0.0_dp)
            allocate (model%mixed(5, m%n), model%heavy(m%n), source=1.0_dp)
            allocate (model%drag(2, m%n), source=0.0_dp)
            heat_alone = model%heat(2, :); push_alone = model%push
        end if
        state%y = flow%y(:2, :); model%ln_n = flow%y(3, :)
        call trace_of_impurity(power, n, lost, side, source=tally(CELL_IONISED, :), atoms=atoms, &
            momentum=momentum)
        allocate (new(0:6, m%n))
        new(0, :) = tally(CELL_NUMBER, :)/m%vol; new(1:, :) = max(n, 0.0_dp)
        share = merge(1.0_dp, 0.5_dp, round == 1)
        carbon = (1 - share)*carbon + share*new
        carbon_lost = (1 - share)*carbon_lost + share*lost
        model%heat(2, :) = (1 - share)*model%heat(2, :) + share*(heat_alone + tally(CELL_POWER, :) - &
            momentum(3, :))
        model%push = (1 - share)*model%push + share*(push_alone + tally(CELL_MOMENTUM, :))
        ! As a line in the speed of the fuel, in which the charges were found.
        momentum(1, :) = momentum(1, :) - momentum(2, :)*speed*flow%y(4, :)
        model%drag = (1 - share)*model%drag + share*momentum(:2, :)
        do a = 1, m%n
            call mixture(exp(flow%y(3, a)), carbon(1:, a), carbon_u, mass_kg/amu, &
                model%rich(:, a), model%mixed(:, a))
            model%heavy(a) = 1 + sum(carbon(1:, a))*carbon_u*amu/(exp(flow%y(3, a))*mass_kg)
        end do
        model%atoms%electrons = model%rich(1, :)
        model%dirt%n = carbon
        carbon_from = (1 - share)*carbon_from + share*[sum(legs(1, :)), sum(legs(2, :)), &
            sum(legs(3, :)), sum(hits(TRI_YIELD, :)), res%sputtered, sum(res%tri(TRI_DEPOSIT, :)), &
            sum(tally(CELL_IONISED, :)), side]
        print '(a, i3, 9es10.2)', ' carbon: chemical, by ions, carbon, atoms, carbon atoms,'// &
            ' back, ionised, beside, ions to wall', round, carbon_from, sum(carbon_lost)
    end subroutine carbon_of_wall

    ! Atoms of carbon [1/s] that the ions of each leg release chemically, those of the fuel and
    ! those of carbon sputter, and the last two times the largest energy [eV] of an atom. The ions are
    ! Maxwellians that fall through the sheath, those of carbon with the flow of the fuel.
    subroutine carbon_released(legs)
        real(dp), intent(out) :: legs(:, :)
        real(dp) :: te, ti, e, y, x0, tail, drop
        integer :: l, k, status
        legs = 0
        do l = 1, m%nlegs
            if (m%tri(l) == 0 .or. .not. flow%wall(3, l) > 0) cycle
            te = exp(flow%y(1, m%from(l))); ti = exp(flow%y(2, m%from(l)))
            legs(1, l) = chemical_yield*flow%wall(3, l)
            e = ion_energy(l)
            call flux_maxwell_yield(sputter(1), ti, max(e - 2*ti, 0.0_dp), y, x0, tail, status)
            if (status /= ATOMIC_OK) error stop 'edge_transport: yield of the fuel'
            legs(2, l) = y*flow%wall(3, l)
            legs(4, l) = legs(2, l)*max(emission_energy_max(mass_kg/amu, carbon_u, carbon_bond_ev, &
                e, .false.), 0.0_dp)
            drop = te/2*log(mass_kg/(2*pi*electron_kg*(1 + ti/te)))
            do k = 1, 6
                if (.not. carbon_lost(k, l) > 0) cycle
                e = k*drop + carbon_u*amu/mass_kg*(te + ti)/2
                call flux_maxwell_yield(sputter(2), ti, e, y, x0, tail, status)
                if (status /= ATOMIC_OK) error stop 'edge_transport: yield of carbon'
                legs(3, l) = legs(3, l) + y*carbon_lost(k, l)
                legs(5, l) = legs(5, l) + y*carbon_lost(k, l)*(e + 2*ti)
            end do
        end do
    end subroutine carbon_released

    ! Carbon of each node and what it does there, its fluxes and its balance.
    subroutine write_carbon()
        real(dp) :: light(3), all_of_it(3), store(6), ne, total(2)
        integer :: a, k, out
        open (newunit=out, file=path//'_carbon.csv', status='replace', action='write')
        write (out, '(a)') 'r_m,phi_rad,z_m,volume_m3,rho,open,electrons_m3,n0_m3,n1_m3,n2_m3,'// &
            'n3_m3,n4_m3,n5_m3,n6_m3,radiation_W_m3,power_from_electrons_W_m3'
        total = 0
        do a = 1, m%n
            ne = flow%y(3, a) + model%rich(1, a)
            light = charges_power(model%dirt, carbon(:, a), flow%y(1, a), ne, light=.true.)
            all_of_it = charges_power(model%dirt, carbon(:, a), flow%y(1, a), ne)
            total = total + m%vol(a)*[light(1), merge(light(1), 0.0_dp, label%rho(a) < 1)]
            write (out, '(5(es14.6,","),i0,10(",",es14.6))') m%x(:, a), m%vol(a), label%rho(a), &
                merge(1, 0, label%open(a)), exp(ne), carbon(:, a), light(1), all_of_it(1)
        end do
        close (out)
        store = [(sum(model%dirt%potential(:k)), k=1, 6)]
        call row('carbon_chemical_s', carbon_from(1), 0.0_dp)
        call row('carbon_by_ions_s', carbon_from(2), 0.0_dp)
        call row('carbon_by_carbon_ions_s', carbon_from(3), 0.0_dp)
        call row('carbon_by_atoms_s', carbon_from(4) + carbon_from(5), 0.0_dp)
        call row('carbon_atoms_to_wall_s', carbon_from(6), 0.0_dp)
        call row('carbon_ionised_s', carbon_from(7), 0.0_dp)
        call row('carbon_ions_to_wall_s', sum(carbon_lost), 0.0_dp)
        call row('carbon_ions_side_s', carbon_from(8), 0.0_dp)
        call row('carbon_radiation_W', total(1), 0.0_dp)
        call row('carbon_radiation_W_inside', total(2), 0.0_dp)
        ! The ions release this on the wall. It is part of radiation_W_impurity.
        call row('power_W_carbon_recombination', qe*sum(matmul(store, carbon_lost)), 0.0_dp)
        do j = 1, mesh%ntag
            do k = 1, 6
                call row('carbon_ions_'//achar(48 + k)//'_'//trim(tag_names(j)), &
                    sum(carbon_lost(k, :), mask=on_tag(j)), 0.0_dp)
            end do
        end do
    end subroutine write_carbon

    ! Ions [1/s] per node through the surfaces in the vacuum and their temperature there, for those
    ! that diffuse less than that of the node.
    function leaked(ti) result(s)
        real(dp), intent(inout), optional :: ti(:)
        real(dp) :: s(m%n), f(4, 3), share
        integer :: a
        s = side_ions(m, model, flow%y)
        if (.not. present(ti) .or. .not. side_leak(2) > 0) return
        do a = 1, m%n
            f = flow_leak(model, a, flow%y(:, a))
            if (.not. min(s(a), f(1, 1)) > 0) cycle
            share = min(f(1, 1)/s(a), 1.0_dp)
            ti(a) = (1 - share)*ti(a) + share*f(1, 3)/f(1, 1)*side_leak(1)/(side_leak(2)*qe)
        end do
    end function leaked

    ! Reflection of the atoms at the wall, none without the tables.
    type(imp_wall_t) function wall_of_atoms(files) result(wall)
        character(len=*), intent(in) :: files(2)
        integer :: status(2)
        if (files(1) == '') return
        wall%reflection = WALL_DATA_SET
        wall%mirror = mirror
        call atomic_read_milca(trim(files(1)), wall%r_n_data, status(1))
        call atomic_read_milca(trim(files(2)), wall%r_e_data, status(2))
        if (any(status /= ATOMIC_OK) .or. wall%r_n_data%quantity /= ATOMIC_REFLECTION_N .or. &
            wall%r_e_data%quantity /= ATOMIC_REFLECTION_E) &
            error stop 'edge_transport: reflection_files or side_files'
    end function wall_of_atoms

    ! Ions [1/s] into the wall per leg, those that bounce and their energy [eV/s]. An ion brings
    ! its heat and falls through the sheath that holds back the electrons.
    function ions_bounce(wall) result(bounce)
        type(imp_wall_t), intent(in) :: wall
        real(dp) :: bounce(3, m%nlegs), e, r_n, r_e, y
        integer :: l, status
        bounce = 0
        do l = 1, m%nlegs
            if (.not. flow%wall(3, l) > 0) cycle
            e = ion_energy(l)
            call wall_response(wall, e, r_n, r_e, y, status, ion_angle_deg)
            bounce(:, l) = flow%wall(3, l)*[1.0_dp, r_n, r_e*e]
        end do
    end function ions_bounce

    ! Mean energy [eV] of the ions of the fuel that hit the wall along leg l.
    real(dp) function ion_energy(l) result(e)
        integer, intent(in) :: l
        real(dp) :: te, ti, ions
        te = exp(flow%y(1, m%from(l))); ti = exp(flow%y(2, m%from(l)))
        ! Ions of an impurity bring their part of the heat.
        ions = exp(model%richer(2, m%from(l)))
        e = max(flow%wall(2, l)/(ions*qe*flow%wall(3, l)), 0.0_dp) + te/2*log(mass_kg/ &
            (2*pi*electron_kg*(1 + ti/te)))
    end function ion_energy

    ! Atoms of the ions into the wall as particles and as fluid in the same plasma.
    subroutine atoms_as_particles()
        type(mc_result_t) :: res(3)
        real(dp), allocatable :: tally(:, :)
        real(dp) :: found(2), inside(2), rate, slope(2), launched
        integer :: a, k, top, out
        top = size(flow%y, 1)
        call atoms_follow(atom_rounds + 1, tally, res)
        open (newunit=out, file=path//'_atoms.csv', status='replace', action='write')
        write (out, '(a)') 'r_m,z_m,volume_m3,rho,atoms_fluid_m3,atoms_particles_m3,'// &
            'ionisation_fluid_m3_s,ionisation_particles_m3_s,mean_energy_atoms_ev,'// &
            'molecules_m3,mean_energy_molecules_ev,ions_of_molecules_m3_s'
        found = 0; inside = 0
        do a = 1, m%n
            call ln_rate(model%atoms%ionisation, flow%y(1, a), flow%y(3, a), rate, slope)
            associate (n1 => [exp(flow%y(top, a)), tally(CELL_NUMBER, a)/m%vol(a)])
                found = found + n1*m%vol(a)
                if (label%rho(a) < 1) inside = inside + n1*m%vol(a)*exp(rate + flow%y(3, a)) + &
                    [0.0_dp, tally(CELL_BORN, a)]
                write (out, '(11(es14.6,","),es14.6)') m%x([1, 3], a), m%vol(a), label%rho(a), n1, &
                    n1(1)*exp(rate + flow%y(3, a)), tally(CELL_IONISED, a)/m%vol(a), &
                    tally(CELL_ENERGY, a)/(qe*max(tally(CELL_NUMBER, a), tiny(1.0_dp))), &
                    tally(CELL_MOLECULES, a)/m%vol(a), &
                    tally(CELL_ENERGY_MOLECULES, a)/(qe*max(tally(CELL_MOLECULES, a), &
                    tiny(1.0_dp))), tally(CELL_BORN, a)/m%vol(a)
            end associate
        end do
        close (out)
        if (allocated(mol)) then
            call row('molecules', sum(tally(CELL_MOLECULES, :)), 0.0_dp)
            call row('ions_of_molecules_s', sum(tally(CELL_BORN, :)), 0.0_dp)
            call row('power_W_electrons_to_molecules', sum(tally(CELL_ELECTRON, :)), 0.0_dp)
        end if
        launched = sum(res%launched)
        if (side_release == 'reflected') then
            call row('atoms_from_side_s', res(3)%launched, 0.0_dp)
            call row('power_W_atoms_from_side', res(3)%started, 0.0_dp)
        end if
        call row('atoms_fluid', found(1), 0.0_dp)
        call row('atoms_particles', found(2), 0.0_dp)
        ! What the plasma does not get back it gave to the wall.
        call atoms_recombined(m, model%atoms, flow%y, tally(1, :))
        if (hollow) where (model%behind) tally(1, :) = 0
        if (atom_rounds > 0) call row('atoms_pumped_s', &
            sum([(sum(res(k)%tri(TRI_DEPOSIT, :)), k=1, 3)]), 0.0_dp)
        if (hollow) call row('atoms_absorbed_inner_s', &
            sum([(res(k)%ends(1, MC_CORE), k=1, 3)]), 0.0_dp)
        if (allocated(model%passing) .and. side_release == 'atoms') tally(1, :) = tally(1, :) + &
            recycling*leaked()
        call row('power_W_atoms_to_wall_particles', launched_w + res(3)%supplied + &
            sum(tally(1, :)*(1.5_dp*qe*exp(flow%y(2, :)) + mass_kg*(speed*flow%y(4, :))**2/2)) - sum(tally(CELL_POWER, :)) + &
            sum(tally(CELL_ELECTRON, :)) - qe*ionisation_ev*sum(tally(CELL_BORN, :)), 0.0_dp)
        call row('share_ionised_inside_fluid', inside(1)/launched, 0.0_dp)
        call row('share_ionised_inside_particles', inside(2)/launched, 0.0_dp)
        call row('share_ionised_particles', &
            sum([(res(k)%ends(1, MC_IONISED), k=1, 3)])/launched, 0.0_dp)
        call row('share_lost_particles', sum([(sum(res(k)%ends(1, [MC_TIME, MC_LOST])), &
            k=1, 3)])/launched, 0.0_dp)
    end subroutine atoms_as_particles

    ! The plasma between the walls with the temperature of the electrons, 1, or of the ions, 2.
    subroutine plasma_on_grid(bg, species, r, z, dr, dz, nk)
        type(edge_bg3d_t), intent(out) :: bg
        integer, intent(in) :: species
        real(dp), intent(out) :: r(:), z(:), dr, dz
        integer, intent(out) :: nk
        real(dp), allocatable :: values(:, :, :, :), sum1(:, :)
        logical, allocatable :: known(:, :, :), before(:, :, :)
        integer :: a, k, l
        associate (r2 => m%grid%r, z2 => m%grid%z)
            dr = r2(2, 1) - r2(1, 1); dz = z2(2, 1) - z2(1, 1)
            r = [(minval(r2) + (maxval(r2) - minval(r2))*(i - 1)/(size(r) - 1), i=1, size(r))]
            z = [(minval(z2) + (maxval(z2) - minval(z2))*(i - 1)/(size(z) - 1), i=1, size(z))]
            nk = max(m%stored, 4)
            allocate (values(BG_NF, size(r), nk, size(z)), source=0.0_dp)
            allocate (known(size(r), nk, size(z)), source=.false.)
            values(BG_T, :, :, :) = qe
            do k = 1, nk
                l = min(k, m%stored)
                do j = 1, size(z)
                    do i = 1, size(r)
                        a = 0
                        if (abs(r(i) - r2(near(r2(:, l), r(i)), l)) < dr .and. &
                            abs(z(j) - z2(near(z2(:, l), z(j)), l)) < dz) &
                            a = m%id(near(r2(:, l), r(i)), near(z2(:, l), z(j)), l)
                        if (cut .and. a == 0) then
                            if (beyond(near(r2(:, l), r(i)), near(z2(:, l), z(j))) == BEYOND_INNER) then
                                known(i, k, j) = .true.
                                values([BG_N, BG_RHO], i, k, j) = [inner_density_m3, -1.0_dp]
                            end if
                        end if
                        if (a == 0) cycle
                        known(i, k, j) = .true.
                        values([BG_N, BG_T, BG_U, BG_RHO], i, k, j) = [exp(flow%y(3, a) + &
                            merge(model%richer(1, a), 0.0_dp, species == 1)), &
                            qe*exp(flow%y(species, a)), speed*flow%y(4, a), label%rho(a) - 1]
                        if (potential) values(BG_PHI, i, k, j) = volt*flow%y(5, a)
                    end do
                end do
            end do
        end associate
        ! The plasma fades beside the mesh. A surface that ends it cuts this off (cells%empty). A
        ! jump here would let the spline oscillate in the plasma.
        do l = 1, size(r) + size(z)
            if (all(known)) exit
            before = known
            do j = 1, size(z)
                do i = 1, size(r)
                    do k = 1, nk
                        if (before(i, k, j)) cycle
                        sum1 = reshape([real(dp) :: ], [BG_NF, 0])
                        do a = max(i - 1, 1), min(i + 1, size(r))
                            if (before(a, k, j)) sum1 = reshape([sum1, values(:, a, k, j)], &
                                [BG_NF, size(sum1, 2) + 1])
                        end do
                        do a = max(j - 1, 1), min(j + 1, size(z))
                            if (before(i, k, a)) sum1 = reshape([sum1, values(:, i, k, a)], &
                                [BG_NF, size(sum1, 2) + 1])
                        end do
                        if (size(sum1, 2) == 0) cycle
                        values(:, i, k, j) = sum(sum1, 2)/size(sum1, 2)
                        values(BG_N, i, k, j) = max(values(BG_N, i, k, j)/3, 1e14_dp)
                        known(i, k, j) = .true.
                    end do
                end do
            end do
        end do
        call bg3d_given(bg, 2*pi/max(field%periods, 1), r, z, values, st)
        if (st /= 0) error stop 'edge_transport: plasma of the particles'
    end subroutine plasma_on_grid

    ! Ions of the sources of the fluid as guiding centres through its plasma, with the
    ! collisions, the diffusion across the field and the potential of the fluid, once with
    ! drifts and once in the same field times 1000, which has none.
    subroutine ions_as_particles()
        type(edge_bg3d_t), target :: bg
        type(edge_scaled_field_t), target :: strong
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: ion
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res(2)
        type(edge_cells_t) :: cells
        real(dp), allocatable :: born(:), arrive(:, :), strip(:, :)
        real(dp) :: r(grid_nodes(1)), z(grid_nodes(2)), dr, dz, x(3), rate, slope(2)
        integer :: a, k, l, nk, out
        call plasma_on_grid(bg, 2, r, z, dr, dz, nk)
        strong%a => field; strong%factor = 1000; strong%periods = field%periods
        space%field => field; space%mesh => mesh; space%bg => bg; plasma%bg => bg
        plasma%mass = [mass_kg]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        ion%mass = mass_kg; ion%d_perp = d_edge_m2_s
        born = flow%fuel*model%source
        if (allocated(model%atoms)) then
            do a = 1, m%n
                call ln_rate(model%atoms%ionisation, flow%y(1, a), flow%y(3, a), rate, slope)
                born(a) = born(a) + exp(flow%y(size(flow%y, 1), a) + flow%y(3, a) + rate)*m%vol(a)
            end do
        end if
        allocate (source%x(3, m%n), source%cdf(m%n))
        do a = 1, m%n
            source%x(:, a) = [m%x(1, a)*cos(m%x(2, a)), m%x(1, a)*sin(m%x(2, a)), m%x(3, a)]
            source%cdf(a) = sum(born(:a))
        end do
        source%rate = sum(born); source%cdf = source%cdf/source%rate
        source%energy = 0; source%charge = 1
        control%markers = ion_markers; control%t_max = 1; control%step_length = 1
        call cells_build(cells, [r(1) - dr/2, r(size(r)) + dr/2], [z(1) - dz/2, &
            z(size(z)) + dz/2], size(r), size(z), merge(1, nk*max(field%periods, 1), nk > m%stored))
        do k = 1, 2
            if (k == 2) space%field => strong
            call mc_run(space, plasma, ion, source, control, res(k), cells)
            if (res(k)%status /= MC_OK) error stop 'edge_transport: ions as particles'
        end do
        open (newunit=out, file=path//'_ions.csv', status='replace', action='write')
        write (out, '(a)') 'r_m,z_m,volume_m3,rho,n_fluid_m3,n_drifts_m3,n_no_drifts_m3'
        do a = 1, m%n
            l = cell_of(cells, source%x(:, a))
            if (l == 0) cycle
            write (out, '(6(es14.6,","),es14.6)') m%x([1, 3], a), m%vol(a), label%rho(a), &
                exp(flow%y(3, a)), [(res(k)%cell(CELL_NUMBER, l), k=1, 2)]/cell_volume(cells, l)
        end do
        close (out)
        ! Fluid and particles at every angle, on the area of one field period.
        allocate (arrive(1, mesh%ntri), strip(6, mesh%nstrip), source=0.0_dp)
        call wall_load(m, flow%wall(3:3, :), field, mesh, 5, arrive)
        do l = 1, mesh%ntri
            if (mesh%strip(l) == 0) cycle
            strip(:, mesh%strip(l)) = strip(:, mesh%strip(l)) + [mesh%area(l)/ &
                max(field%periods, 1), arrive(1, l), (res(k)%tri([TRI_COUNT, TRI_ENERGY], l), &
                k=1, 2)]
        end do
        open (newunit=out, file=path//'_ion_strips.csv', status='replace', action='write')
        write (out, '(a)') 'surface,s_m,r_m,z_m,ions_fluid_m2_s,ions_drifts_m2_s,'// &
            'q_drifts_W_m2,ions_no_drifts_m2_s,q_no_drifts_W_m2'
        do l = 1, mesh%nstrip
            if (.not. strip(1, l) > 0) cycle
            write (out, '(a,8(",",g0))') trim(tag_names(mesh%strip_tag(l))), &
                (mesh%s_lo(l) + mesh%s_hi(l))/2, mesh%strip_rz(:, l), strip(2:, l)/strip(1, l)
        end do
        close (out)
        do k = 1, 2
            x(1) = sum(res(k)%tri(TRI_COUNT, :))/source%rate
            call row('share_ions_at_wall_'//trim(merge('drifts   ', 'no_drifts', k == 1)), x(1), &
                0.0_dp)
        end do
    end subroutine ions_as_particles

    pure integer function near(grid, x)
        real(dp), intent(in) :: grid(:), x
        near = minloc(abs(grid - x), 1)
    end function near

    ! Loads of the targets over one field period: per triangle, and per strip with the mean
    ! and the largest value among bins of half a step between planes around the torus. The
    ! ions that arrive are what a probe in the target measures.
    subroutine write_loads()
        real(dp), allocatable :: load(:, :), angle(:), bin(:, :, :), arrive(:, :)
        real(dp) :: period, top(2)
        integer :: t, k, out, bins
        integer, parameter :: lines = 5      ! through each cell, in R and Z
        ! Te, Ti and potential at the sheath are means over the ions that arrive.
        allocate (load(7, mesh%ntri), arrive(7, m%nlegs), source=0.0_dp)
        arrive(:2, :) = state%wall
        if (allocated(flow%wall)) then
            arrive(3, :) = flow%wall(3, :)
            arrive(4:6, :) = flow%plate(:3, :)*spread(arrive(3, :), 1, 3)
            arrive(7, :) = flow%plate(4, :)
        end if
        call wall_load(m, arrive, field, mesh, lines, load)
        period = 2*pi/max(field%periods, 1)
        ! An axisymmetric plasma is one plane, whose lines end somewhere around the torus.
        bins = merge(1, 2*m%stored, m%stored == 1)
        angle = modulo(atan2(sum(mesh%v(2, :, :), 1), sum(mesh%v(1, :, :), 1)), 2*pi)
        allocate (bin(8, mesh%nstrip, bins), source=0.0_dp)
        do t = 1, mesh%ntri
            if (mesh%strip(t) == 0 .or. .not. angle(t) < period*(1 + 1e-9_dp)) cycle
            k = min(int(angle(t)/period*bins) + 1, bins)
            bin(:, mesh%strip(t), k) = bin(:, mesh%strip(t), k) + [mesh%area(t), load(:, t)]
        end do
        open (newunit=out, file=path//'_strips.csv', status='replace', action='write')
        write (out, '(a)') 'surface,s_m,r_m,z_m,q_e_W_m2,q_i_W_m2,ions_m2_s,largest_q_W_m2,'// &
            'te_ev,ti_ev,potential_v,current_A_m2'
        do i = 1, mesh%nstrip
            if (mesh%strip_tag(i) == 1 .or. .not. sum(bin(1, i, :)) > 0) cycle
            top(1) = maxval(sum(bin(2:3, i, :), 1)/max(bin(1, i, :), tiny(1.0_dp)), &
                mask=bin(1, i, :) > 0)
            write (out, '(a,11(",",g0))') trim(tag_names(mesh%strip_tag(i))), &
                (mesh%s_lo(i) + mesh%s_hi(i))/2, mesh%strip_rz(:, i), &
                sum(bin(2:4, i, :), 2)/sum(bin(1, i, :)), top(1), &
                sum(bin(5:7, i, :), 2)/max(sum(bin(4, i, :)), tiny(1.0_dp)), &
                sum(bin(8, i, :))/sum(bin(1, i, :))
        end do
        close (out)
        if (m%stored > 1) then
            open (newunit=out, file=path//'_loads.csv', status='replace', action='write')
            write (out, '(a)') 'surface,phi_rad,r_m,z_m,area_m2,q_e_W_m2,q_i_W_m2,ions_m2_s'
            do t = 1, mesh%ntri
                if (mesh%tag(t) == 1 .or. .not. sum(load(:2, t)) > 0) cycle
                write (out, '(a,7(",",g0))') trim(tag_names(mesh%tag(t))), angle(t), &
                    hypot(sum(mesh%v(1, :, t)), sum(mesh%v(2, :, t)))/3, &
                    sum(mesh%v(3, :, t))/3, mesh%area(t), load(:3, t)/mesh%area(t)
            end do
            close (out)
        end if
        do j = 2, mesh%ntag
            if (count(mesh%tag == j) == 0) cycle
            top = 0
            if (count(mesh%strip_tag == j) == 0) top = maxval(sum(load(:2, :), 1)/mesh%area, &
                mask=mesh%tag == j)
            do i = 1, mesh%nstrip
                if (mesh%strip_tag(i) /= j .or. .not. sum(bin(1, i, :)) > 0) cycle
                top(1) = max(top(1), sum(bin(2:3, i, :))/sum(bin(1, i, :)))
                top(2) = max(top(2), maxval(sum(bin(2:3, i, :), 1)/ &
                    max(bin(1, i, :), tiny(1.0_dp)), mask=bin(1, i, :) > 0))
            end do
            call row('largest_mean_load_W_m2_'//trim(tag_names(j)), top(1), 0.0_dp)
            call row('largest_load_W_m2_'//trim(tag_names(j)), top(2), 0.0_dp)
        end do
        close (csv)
    end subroutine write_loads
end program edge_transport_main
